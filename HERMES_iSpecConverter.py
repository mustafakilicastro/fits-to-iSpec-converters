"""
HERMES_iSpecConverter.py
========================
Converts Mercator/HERMES 1D FITS spectra into iSpec-compatible ASCII
spectra (waveobs, flux, err) and generates summary observation logs (.txt/.xlsx).

Attribution & Adaptation Note:
------------------------------
Adapted from an internal ESO Phase 3 (SPECTRUM V2.0) to iSpec conversion
workflow used within the stellar astrophysics research group at Ege University.
Extended and implemented by Mustafa Kılıç for Mercator/HERMES FITS data:
  - Reconstructs wavelength arrays from WCS keywords (CRPIX1, CRVAL1, CDELT1/CD1_1).
  - Converts logarithmic wavelength grids (CTYPE1 containing 'log') to linear nm.
  - Estimates flux uncertainty arrays from header SNR keywords (SNR, SNR65, SNR50, SNR81).
  - Uses existing BVCOR/BJD headers or computes barycentric corrections via PyAstronomy.
  - Resamples onto a uniform linear wavelength grid preserving blue-end resolution.
"""

import sys
import os
from astropy.io import fits as pyfits
from astropy.constants import c
from astropy.coordinates import EarthLocation
from astropy import units as u
import numpy as np
import datetime
from PyAstronomy import pyasl
import matplotlib.pyplot as plt


class Spectrum:

    def __init__(self, fname):
        self.fname = fname
        with pyfits.open(fname) as hdulist:
            self.Master_Header = hdulist[0].header.copy()
            flux = np.array(hdulist[0].data, dtype=np.float64).squeeze()

        naxis1 = len(flux)
        crpix1 = float(self.Master_Header.get("CRPIX1", 1.0))
        crval1 = float(self.Master_Header["CRVAL1"])
        cdelt1 = float(self.Master_Header.get("CDELT1", self.Master_Header.get("CD1_1")))
        ctype1 = str(self.Master_Header.get("CTYPE1", "")).strip().lower()

        pix = np.arange(naxis1, dtype=np.float64) + 1.0 - crpix1
        if "log" in ctype1:
            wave_ang = np.exp(crval1 + pix * cdelt1)
        else:
            wave_ang = crval1 + pix * cdelt1

        # Angstrom -> nm dönüşümü
        self.wave = wave_ang / 10.0
        self.flux = flux

        # SNR değerini okuyarak iSpec için hata dizisi oluştur
        snr = float(
            self.Master_Header.get(
                "SNR",
                self.Master_Header.get(
                    "SNR65",
                    self.Master_Header.get(
                        "SNR50",
                        self.Master_Header.get("SNR81", 100.0),
                    ),
                ),
            )
        )
        self.snr = snr
        if snr > 0:
            self.err = np.where(np.isfinite(self.flux) & (self.flux > 0), np.abs(self.flux) / snr, 0.0)
        else:
            self.err = np.zeros_like(self.flux)

        valid_mask = np.isfinite(self.flux)
        if np.any(valid_mask) and np.mean(self.flux[valid_mask]) < 1e-5:
            mean_flux = np.mean(self.flux[valid_mask])
            self.err = self.err / mean_flux
            self.flux = self.flux / mean_flux

    def get_header(self):
        obs_date = str(self.Master_Header["DATE-OBS"]).strip()
        exp = float(self.Master_Header["EXPTIME"])
        obj = str(self.Master_Header["OBJECT"]).strip()

        RA = float(self.Master_Header.get("OBJ_RA", self.Master_Header["RA"]))
        Dec = float(self.Master_Header.get("OBJ_DEC", self.Master_Header["DEC"]))

        # Barycentric hız düzeltmesi ve BJD/HJD hesaplaması
        if "BVCOR" in self.Master_Header and "BJD" in self.Master_Header:
            self.calc_barycorr = float(self.Master_Header["BVCOR"])
            mid_time = float(self.Master_Header["BJD"]) - 2.4e6
            obs_time = mid_time - (exp / 2.0) / 86400.0
            end_time = mid_time + (exp / 2.0) / 86400.0
        else:
            loc = EarthLocation.from_geocentric(
                float(self.Master_Header["OBSGEO-X"]) * u.m,
                float(self.Master_Header["OBSGEO-Y"]) * u.m,
                float(self.Master_Header["OBSGEO-Z"]) * u.m,
            )
            geolong = loc.lon.deg
            geolat = loc.lat.deg
            geoalt = loc.height.to(u.m).value

            self.calc_barycorr, obs_time = pyasl.helcorr(
                obs_long=geolong,
                obs_lat=geolat,
                obs_alt=geoalt,
                ra2000=RA,
                dec2000=Dec,
                jd=pyasl.jdcnv(datetime.datetime.fromisoformat(obs_date)),
            )
            obs_time = obs_time - 2.4e6
            end_time = obs_time + exp / 86400.0
            mid_time = (obs_time + end_time) / 2.0

        mjd_start = float(self.Master_Header["MJD-OBS"])
        mjd_end = float(self.Master_Header.get("MJD-END", mjd_start + exp / 86400.0))
        mid_mjd = (mjd_start + mjd_end) / 2.0

        # Mavi uçtaki örnekleme adımını koruyarak sabit nm adımı belirle (~0.002 nm)
        valid_wave = self.wave[np.isfinite(self.flux)]
        self.spec_bin = round(float(np.min(np.diff(valid_wave))), 4)
        if self.spec_bin <= 0:
            self.spec_bin = 0.002

        telescope = str(self.Master_Header.get("TELESCOP", "Mercator")).strip()
        instrument = str(self.Master_Header.get("INSTRUME", "HERMES")).strip()
        programme_ID = str(self.Master_Header.get("PROG_ID", "UNKNOWN")).strip()
        product_category = str(
            self.Master_Header.get("PRODCATG", self.Master_Header.get("OBSMODE", "HRF_OBJ"))
        ).strip()
        reference_frame = str(self.Master_Header.get("SPECSYS", "TOPOCENT")).strip()

        fibmode = str(self.Master_Header.get("FIBMODE", "HRF")).strip().upper()
        resolution = self.Master_Header.get("SPEC_RES", 85000 if fibmode == "HRF" else 62000)

        wmin_raw = float(np.min(valid_wave))
        wmax_raw = float(np.max(valid_wave))

        if reference_frame == "TOPOCENT" or (reference_frame != "BARYCENT" and reference_frame != "HELIOCEN"):
            self.shift_flag = True
            self.lambda_0 = round(wmin_raw + self.calc_barycorr * wmin_raw / (c.cgs.value * 1e-5), 4)
            self.lambda_1 = round(wmax_raw + self.calc_barycorr * wmax_raw / (c.cgs.value * 1e-5), 4)
        else:
            self.shift_flag = False
            self.lambda_0 = round(wmin_raw, 4)
            self.lambda_1 = round(wmax_raw, 4)

        self.out_name = f"{mid_time:.5f}_{self.lambda_0*10:.3f}_{self.spec_bin*10:.3f}_{0:.3f}_{instrument}.txt"

        self.header_str = (
            f"{self.fname}\t{programme_ID}\t{telescope}\t{instrument}\t{resolution}\t{obs_date}\t{obj}\t"
            + f"{RA:.4f}\t{Dec:.4f}\t{exp:.2f}\t{self.snr:.3f}\t{self.lambda_0:.4f}\t{self.lambda_1:.4f}\t{self.spec_bin:.4f}\t"
            + f"{obs_time:.5f}\t{end_time:.5f}\t{mid_time:.5f}\t{mjd_start:.5f}\t{mjd_end:.5f}\t{mid_mjd:.5f}\t{self.calc_barycorr:.3f}\t{product_category}\t"
            + f"{reference_frame}\t{self.out_name}"
        )

    def get_header_str(self):
        return self.header_str

    def resample_spectrum(self):
        wave_shifted = self.wave.copy()
        if self.shift_flag:
            wave_shifted = wave_shifted + self.calc_barycorr * wave_shifted / (c.cgs.value * 1e-5)

        valid = np.isfinite(self.flux)
        self.wlArr = np.arange(start=self.lambda_0, stop=self.lambda_1, step=self.spec_bin)
        self.flArr = np.interp(self.wlArr, wave_shifted[valid], self.flux[valid])
        self.errArr = np.interp(self.wlArr, wave_shifted[valid], self.err[valid])

    def write_spectrum(self):
        self.get_header()
        self.resample_spectrum()
        if not os.path.exists("iSpecFiles"):
            os.makedirs("iSpecFiles")
        np.savetxt(
            fname="iSpecFiles/" + self.out_name,
            X=np.column_stack((self.wlArr, self.flArr, self.errArr)),
            header="waveobs\tflux\terr",
            delimiter="\t",
            fmt="%.5f %.10f %.10f",
        )

    def plot(self):
        plt.figure(num=1, figsize=(16, 9), tight_layout=True)
        plt.plot(self.wlArr, self.flArr)


if __name__ == "__main__":
    if sys.platform == "win32":
        import glob
        args = glob.glob(sys.argv[1])
        args.sort()
    elif sys.platform == "linux":
        args = sys.argv[1:]

    if len(args) == 0:
        print("No filename given.")
        sys.exit()

    t = datetime.datetime.now()

    objList = []
    for fname in args:
        objList.append(Spectrum(fname))

    with open("HeaderParameterList.txt", "w") as f:
        f.write(
            "No.\tFile_Name\tProgramme_ID\tTelescope\tInstrument\tResolution\tObservation_Date\tObject\tRA\t"
            + "Dec\tExposure\tSNR\tLambda_Min\tLambda_Max\tLambda_Step\tHJD_Start\tHJD_End\tMidExposure_HJD\t"
            + "MJD_Start_from_Header\tMJD_End_from_Header\tMID_MJD\tCalc_BaryCorr\tProduct_Category\tReference_Frame\tOutput_FileName\n"
        )
        for i, obj in enumerate(objList):
            try:
                obj.write_spectrum()
                f.write(f"{i}\t{obj.get_header_str()}\n")
                obj.plot()
            except KeyError as e:
                print(f"KeyError in {args[i]}: {e}")
                continue

    import pandas as pd
    df = pd.read_csv("HeaderParameterList.txt", sep="\t")
    df.to_excel("HeaderParameterList.xlsx", index=False)
    plt.xlabel("Wavelength (nm)")
    plt.ylabel("Flux")
    t = datetime.datetime.now() - t
    print(f"{len(objList)} {('spectrum was' if len(objList) == 1 else 'spectra were')} converted.\nElapsed time: {t}")
    plt.show()

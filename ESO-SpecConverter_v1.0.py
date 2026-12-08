"""
ESO-SpecConverter_v1.0.py
=========================
Converts ESO Phase 3 SPECTRUM V1.0 FITS files into iSpec-compatible ASCII
spectra (waveobs, flux, err) and generates summary observation logs (.txt/.xlsx).

Attribution & Adaptation Note:
------------------------------
Adapted from an internal ESO Phase 3 (SPECTRUM V2.0) to iSpec conversion
workflow used within the stellar astrophysics research group at Ege University.
Extended and implemented by Mustafa Kılıç to support legacy ESO SPECTRUM V1.0
binary tables:
  - Parses 1-row binary table arrays from HDU[1] (wavelength, flux, error) and TUNIT1 scaling.
  - Derives UTC ISO timestamps directly from MJD-OBS when DATE-OBS is absent.
  - Computes geocentric Heliocentric Julian Dates (HJD) and validates SPECSYS
    frames (HELIOCEN / BARYCENT) where observatory coordinates are omitted.
"""

import sys
import os
import datetime
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from astropy.io import fits as pyfits
from astropy.time import Time
from astropy.coordinates import SkyCoord, EarthLocation
import astropy.units as u


class Spectrum:

    def __init__(self, fname):
        with pyfits.open(fname) as hdulist:
            self.fname = fname
            spec_data = hdulist[1].data
            self.Spectrum_Header = hdulist[1].header.copy()
            self.Master_Header = hdulist[0].header.copy()

        self.wave = np.array(spec_data[0][0], dtype=np.float64)
        self.flux = np.array(spec_data[0][1], dtype=np.float64)
        self.err = np.array(spec_data[0][2], dtype=np.float64)

        tunit1 = str(self.Spectrum_Header["TUNIT1"]).strip()
        if tunit1 in ("angstrom", "Angstrom"):
            self.wave = self.wave / 10.0

        valid_flux = self.flux[~np.isnan(self.flux)]
        if np.mean(valid_flux) < 1e-5:
            mean_flux = np.mean(valid_flux)
            self.err = self.err / mean_flux
            self.flux = self.flux / mean_flux

    def get_header(self):
        mjd_start = float(self.Master_Header["MJD-OBS"])
        mjd_end = float(self.Master_Header["MJD-END"])
        mid_mjd = (mjd_start + mjd_end) / 2.0

        # V1.0 hdul[0] içinde DATE-OBS bulunmadığından doğrudan MJD-OBS'tan UTC ISO üretilir
        obs_date = Time(mjd_start, format="mjd", scale="utc").isot

        RA = float(self.Master_Header["RA"])
        Dec = float(self.Master_Header["DEC"])
        exp = float(self.Master_Header["EXPTIME"])
        obj = str(self.Master_Header["OBJECT"]).strip()

        coord = SkyCoord(ra=RA * u.deg, dec=Dec * u.deg, frame="icrs")
        geocenter = EarthLocation.from_geocentric(0.0, 0.0, 0.0, unit=u.m)
        t_start = Time(mjd_start, format="mjd", scale="utc", location=geocenter)
        t_end = Time(mjd_end, format="mjd", scale="utc", location=geocenter)

        obs_time = (t_start.jd + t_start.light_travel_time(coord, kind="heliocentric").value) - 2.4e6
        end_time = (t_end.jd + t_end.light_travel_time(coord, kind="heliocentric").value) - 2.4e6
        mid_time = (obs_time + end_time) / 2.0

        snr = float(self.Master_Header["SNR"])
        self.spec_bin = round(float(self.Master_Header["SPEC_BIN"]), 4)
        telescope = str(self.Master_Header["TELESCOP"]).strip()
        instrument = str(self.Master_Header["INSTRUME"]).strip()
        programme_ID = str(self.Master_Header["PROG_ID"]).strip()
        product_category = str(self.Master_Header["PRODCATG"]).strip()
        reference_frame = str(self.Master_Header["SPECSYS"]).strip()
        resolution = self.Master_Header["SPEC_RES"]

        if reference_frame in ("HELIOCEN", "BARYCENT"):
            self.shift_flag = False
            self.calc_barycorr = 0.0
            self.lambda_0 = round(float(self.Master_Header["WAVELMIN"]), 4)
            self.lambda_1 = round(float(self.Master_Header["WAVELMAX"]), 4)
        else:
            raise ValueError(
                f"{self.fname}: SPECSYS='{reference_frame}' için barysentrik düzeltme gerekiyor "
                "ancak V1.0 başlığında gözlemevi koordinatları (ESO TEL GEOLON/GEOLAT/GEOELEV) yok."
            )

        self.out_name = f"{mid_time:.5f}_{self.lambda_0*10:.3f}_{self.spec_bin*10:.3f}_{0:.3f}_{instrument}.txt"

        self.header_str = (
            f"{self.fname}\t{programme_ID}\t{telescope}\t{instrument}\t{resolution}\t{obs_date}\t{obj}\t"
            f"{RA:.4f}\t{Dec:.4f}\t{exp:.2f}\t{snr:.3f}\t{self.lambda_0:.4f}\t{self.lambda_1:.4f}\t{self.spec_bin:.4f}\t"
            f"{obs_time:.5f}\t{end_time:.5f}\t{mid_time:.5f}\t{mjd_start:.5f}\t{mjd_end:.5f}\t{mid_mjd:.5f}\t{self.calc_barycorr:.3f}\t{product_category}\t"
            f"{reference_frame}\t{self.out_name}"
        )

    def get_header_str(self):
        return self.header_str

    def resample_spectrum(self):
        valid = ~np.isnan(self.flux)
        self.wlArr = np.arange(start=self.lambda_0, stop=self.lambda_1, step=self.spec_bin)
        self.flArr = np.interp(self.wlArr, self.wave[valid], self.flux[valid])
        self.errArr = np.interp(self.wlArr, self.wave[valid], self.err[valid])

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
            fmt="%.5f %.10f %.10f"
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
            "Dec\tExposure\tSNR\tLambda_Min\tLambda_Max\tLambda_Step\tHJD_Start\tHJD_End\tMidExposure_HJD\t"
            "MJD_Start_from_Header\tMJD_End_from_Header\tMID_MJD\tCalc_BaryCorr\tProduct_Category\tReference_Frame\tOutput_FileName\n"
        )
        for i, obj in enumerate(objList):
            try:
                obj.write_spectrum()
                f.write(f"{i}\t{obj.get_header_str()}\n")
                obj.plot()
            except KeyError as e:
                print(f"{args[i]} -> Missing key: {e}")
                continue

    df = pd.read_csv("HeaderParameterList.txt", sep="\t")
    df.to_excel("HeaderParameterList.xlsx", index=False)
    plt.xlabel("Wavelength (nm)")
    plt.ylabel("Flux")
    t = datetime.datetime.now() - t
    print(f"{len(objList)} {('spectrum was' if len(objList) == 1 else 'spectra were')} converted.\nElapsed time: {t}")
    plt.show()

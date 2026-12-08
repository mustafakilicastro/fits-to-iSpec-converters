# FITS to iSpec Spectrum Converters (ESO V1.0 & HERMES)

Personal Python utilities developed to batch-convert observatory FITS spectra into `iSpec`-compatible ASCII files and generate structured observation metadata logs.

## Background & Attribution
These scripts are adapted from an internal ESO Phase 3 (`SPECTRUM V2.0`) to `iSpec` conversion workflow used within the stellar astrophysics research group at Ege University. Extended and implemented by Mustafa Kılıç to support legacy ESO `SPECTRUM V1.0` binary tables and Mercator/HERMES logarithmic-wavelength FITS spectra.

## Scripts

1. **`ESO-SpecConverter_v1.0.py`**
   - Parses legacy ESO Phase 3 `SPECTRUM V1.0` 1-row binary table extensions (`HDU[1]`: wavelength, flux, error).
   - Converts Angstrom wavelength arrays to nanometers (`TUNIT1`), reconstructs UTC ISO timestamps from `MJD-OBS`, computes geocentric Heliocentric Julian Dates (`HJD`), and validates `SPECSYS` reference frames (`HELIOCEN` / `BARYCENT`).

2. **`HERMES_iSpecConverter.py`**
   - Reads 1D FITS spectra from the Mercator/HERMES spectrograph (`HDU[0]`).
   - Reconstructs wavelength grids from WCS keywords (`CRPIX1`, `CRVAL1`, `CDELT1`/`CD1_1`) and converts logarithmic wavelength scales (`CTYPE1` containing `log`) into linear nanometer grids.
   - Synthesizes flux uncertainty arrays from header `SNR` keywords (`SNR`, `SNR65`, `SNR50`, `SNR81`), applies barycentric radial velocity corrections (`BVCOR` or `PyAstronomy.pyasl.helcorr`), and resamples onto a uniform linear wavelength step.

## Outputs
Running either script generates the following outputs in the working directory:

* **`iSpecFiles/` (Directory):** Contains individual resampled spectra formatted for direct import into `iSpec`:
  * **Filename convention:** `<MidExposure_HJD>_<LambdaMin_A>_<LambdaStep_A>_0.000_<Instrument>.txt`
  * **Columns (tab-separated):** `waveobs` (nm), `flux`, `err`
* **`HeaderParameterList.txt` & `HeaderParameterList.xlsx`:** Tabular observation logs summarizing key FITS header and derived parameters for each spectrum (`File_Name`, `Programme_ID`, `Telescope`, `Instrument`, `Resolution`, `Observation_Date`, `Object`, `RA`, `Dec`, `Exposure`, `SNR`, `Lambda_Min`, `Lambda_Max`, `Lambda_Step`, `HJD_Start`, `HJD_End`, `MidExposure_HJD`, `MJD_Start`, `MJD_End`, `MID_MJD`, `Calc_BaryCorr`, `Product_Category`, `Reference_Frame`, `Output_FileName`).

## Usage
```bash
python ESO-SpecConverter_v1.0.py *.fits
python HERMES_iSpecConverter.py *.fits

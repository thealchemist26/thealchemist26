<p><img src="assets/banner.svg" width="100%" alt="Mass spectrometry software: free, open-source tools for spectra and images. A MALDI image of a fingermark and its mass spectrum."></p>

Hi, I'm [@thealchemist26](https://github.com/thealchemist26) (he/him) 👋 I work on mass spectral data processing and analysis, and I build the tools below in Python. **I'd like to collaborate** on projects in this area.

## Main projects

<a href="https://github.com/thealchemist26/MSIView-MassSpecImaging-Software"><img src="assets/msiview.svg" width="100%" alt="MSIView: see where each ion is in your sample. Three ion images of a real fingermark, two of them with the same ridge pattern."></a>

**[MSIView](https://github.com/thealchemist26/MSIView-MassSpecImaging-Software)** is a viewer for mass spectrometry imaging, made for MALDI and DESI images in imzML format. It shows the image of any m/z, ranks peaks by how clear a pattern they have, and finds other ions with the same pattern.

<a href="https://github.com/thealchemist26/MSIView-MassSpecImaging-Software/releases/latest/download/MSIView-Setup.exe"><img src="assets/download-msiview.svg" height="42" alt="Download MSIView for Windows"></a>

<details>
<summary>Watch MSIView in use</summary>
<br>
<img src="https://raw.githubusercontent.com/thealchemist26/MSIView-MassSpecImaging-Software/main/docs/msiview-demo.gif" alt="MSIView opening a fingermark image, listing its peaks and finding ions with the same ridge pattern">
</details>

<br>

<a href="https://github.com/thealchemist26/MSMatchView"><img src="assets/msmatchview.svg" width="100%" alt="MSMatchView: match your peaks to compounds. A simulated spectrum with peaks labelled nicotine, caffeine, lidocaine, palmitic acid and stearic acid."></a>

**[MSMatchView](https://github.com/thealchemist26/MSMatchView)** plots a mass spectrum and searches PubChem, LIPID MAPS, ChEBI, ChEMBL or your own library for compounds that fit each peak. It can also correct the mass scale, and it estimates how many matches could be chance.

<a href="https://github.com/thealchemist26/MSMatchView/releases/latest/download/MSMatchView-Setup.exe"><img src="assets/download-msmatchview.svg" height="42" alt="Download MSMatchView for Windows"></a>

<details>
<summary>Watch MSMatchView in use</summary>
<br>
<img src="https://raw.githubusercontent.com/thealchemist26/MSMatchView/main/docs/msmatchview-demo.gif" alt="MSMatchView loading a simulated spectrum, correcting its mass scale and labelling the peaks">
</details>

<br>

Both are in beta and also run on Mac and Linux with Python. The images of the fingermark are real MALDI data, at 25 µm per pixel. The MSMatchView spectrum is simulated.

## More tools

| Tool | What it does |
| --- | --- |
| [DESI Solvent Simulator](https://github.com/thealchemist26/desi-solvent-simulator) | Simulates DESI solvent flow over fingerprint ridges |
| [MS Peak Detection & Processing](https://github.com/thealchemist26/MS-Peak-Detection-Processing) | Smooths spectra, corrects the baseline and detects peaks |
| [Peak Picking and Intensity Filtering](https://github.com/thealchemist26/Mass-Spectrometry-Peak-Picking-Intensity-Filtering-and-Visualization) | Extracts and filters peaks from Excel files |
| [MS Spectrum SNR](https://github.com/thealchemist26/MS_Spectrum_SNR) | Calculates the signal-to-noise ratio of a peak |
| [Peptide Signature Finder](https://github.com/thealchemist26/peptide_signature_finder) | Matches peaks to peptide signatures within a ppm tolerance |
| [Bayesian-Opt-Expert](https://github.com/thealchemist26/Bayesian-Opt-Expert) | Suggests the next experiment to run |

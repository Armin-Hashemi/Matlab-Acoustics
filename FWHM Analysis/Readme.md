# FWHM Analysis of Sound Absorption

A MATLAB script for analysing the frequency-dependent sound absorption coefficient of acoustic absorbers using the Full Width at Half Maximum (FWHM) method.

## Features

- Identification of the maximum sound absorption coefficient.
    
- Determination of the resonance frequency.
    
- Calculation of lower and upper half-maximum frequencies.
    
- Calculation of Full Width at Half Maximum (FWHM).
    
- Estimation of the resonance quality factor (Q).
    
- Calculation of the average absorption coefficient within the FWHM range.
    
- Visualization of the absorption spectrum and FWHM region.
    

## Input Data

The script requires a text file named `alpha.txt` containing two numerical columns:

|Column|Description|Unit|
|---|---|---|
|1|Frequency|Hz|
|2|Sound absorption coefficient|-|

Lines beginning with `%` are treated as comments.

## Methodology

The analysis is based on the following equations:

**Half-maximum absorption level**

[  
\alpha_{\mathrm{half}}=\frac{\alpha_{\max}}{2}  
]

**Full Width at Half Maximum**

[  
FWHM=f_2-f_1  
]

**Quality factor**

[  
Q=\frac{f_{\mathrm{peak}}}{FWHM}  
]

**Average absorption coefficient**

[  
\overline{\alpha}=  
\frac{1}{f_2-f_1}  
\int_{f_1}^{f_2}\alpha(f),df  
]

Linear interpolation is used to determine the half-maximum frequencies, while numerical integration is performed using the trapezoidal rule.

## How to Use

1. Download or clone this repository.
    
2. Place your absorption data file (`alpha.txt`) in the same directory as the MATLAB script.
    
3. Open `FWHM_Analysis.m` in MATLAB.
    
4. Run the script.
    
5. View the calculated acoustic parameters in the Command Window and the resulting absorption plot.
    

## Requirements

- MATLAB with support for `readmatrix` and `yline`.
    
- Input data containing a dominant absorption peak with half-maximum crossings on both sides.
    

## Authors and Contributions

- **Original author:** Armin Hashemi
    
- **Documentation and code improvement:** ChatGPT (OpenAI)
    

## License

See the LICENSE file for details.
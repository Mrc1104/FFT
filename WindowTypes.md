| Window | Main-Lobe Width | Highest Side Lobe | Scalloping Loss | Best Use Case |
| :--- | :--- | :--- | :--- | :--- |
| **Rectangular** (None) | Narrowest (2 bins) | -13 dB | 3.92 dB | Transients shorter than the window, broadband white noise, or signals with an exact integer number of cycles in the frame. |
| **Hann (Hanning)** | Medium (4 bins) | -31.5 dB | 1.42 dB | Best general-purpose default when the signal content is unknown; balances resolution and leakage. |
| **Hamming** | Medium (4 bins) | -42.7 dB | 1.75 dB | Separating two closely spaced tones of different amplitudes (better first side lobe than Hann, though distant side lobes decay slower). |
| **Blackman** | Wide (6 bins) | -58 dB | 1.10 dB | General harmonic analysis where lower leakage matters more than narrow peak width. |
| **Blackman-Harris** (4-term) | Wide (8 bins) | -92 dB | 0.83 dB | High-dynamic-range measurements (e.g., ADC SNR/THD testing, spotting tiny spurs next to a strong carrier). |
| **Kaiser** | Adjustable (β) | Adjustable | Adjustable | Tuning the exact trade-off between main-lobe width and side-lobe height via a single shape parameter β. |
| **Flat Top** | Widest (10 bins) | -93 dB | **< 0.02 dB** | Accurate single-tone peak amplitude calibration when a frequency falls between FFT bins. |


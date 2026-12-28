# Multirate signal processing and filter banks

**Jingbo Yue · Purdue University · ECE 538 · Fall 2026**

[Technical brief (PDF)](docs/filter-banks.pdf) · [MATLAB scripts](matlab/) · [NumPy results](results/numpy-check.csv) · [MATLAB reference data](reference/)

## How does a path map to frequency?

![A highlighted route through the binary tree and its cumulative magnitude response after each of three stages.](media/filter-banks.gif)

The highlighted route on the left identifies a channel. On the right, each trace shows the cumulative magnitude response for the corresponding path prefix from 0 to π radians per sample. The final trace shows the equivalent analysis filter.

Each bit selects either the truncated bandpass prototype (0) or its spectral complement (1). The three stages evaluate those responses at ω, 2ω and 4ω. Moving from zero to π/2 visits channels **7, 6, 4, 5, 1, 0, 2, 3**. From π/2 to π the order reverses. An 8192-point FFT shows the reflection about π/2. Channel 3 occupies the two adjacent central intervals, which meet at π/2. The channel numbers above the plot identify the largest response at each interval midpoint.

[Tree analysis](matlab/tree_analysis.m) constructs eight equivalent filters by convolving the three stages after inserting zeros. Each 401-tap pair sums to a delayed impulse. The sum across all eight paths is a unit impulse delayed by 200 × (1 + 2 + 4) = 1,400 samples. This checks the analysis tree alone. Reconstruction after decimation requires a separate test.

## Reproduce the MATLAB frequency-response comparison

Run `python verify_matlab.py` with Python 3.10+ and NumPy. The [verifier](verify_matlab.py) independently computes six stage responses and eight equivalent channel responses. It compares all 8,192 shifted FFT bins per curve with [archived MATLAB magnitudes](reference/README.md). No MATLAB installation or original figure files are required.

Across **114,688 values**, the largest absolute difference was **8.88 × 10⁻¹⁶** with NumPy 2.3.5. The check prints the largest discrepancy and its bin for each curve and fails above 10⁻¹⁵ with zero relative tolerance. Floating-point rounding can vary across FFT implementations. This comparison covers magnitudes only. The reconstruction errors below use a separate time-domain experiment.

## How accurately can the bank reconstruct the input?

[Reconstruction](matlab/reconstruction.m) compares Haar and two truncated square-root raised-cosine (SRRC) designs. The three reconstruction designs use different prototypes from the complementary pair above. Each branch keeps every eighth sample. Synthesis upsamples and applies time-reversed filters. For prototype length L, the effective filter has 7(L − 1) + 1 taps. After removing the delay, the metric is the L2 norm of the residual divided by the L2 norm of the input.

| Design | Roll-off | Delay in samples | MATLAB course record | Independent NumPy run |
|---|---:|---:|---:|---:|
| Haar, 2 taps | — | 7 | Roundoff | Roundoff |
| SRRC, 32 taps | 0.35 | 217 | 0.5827% | 0.5221% |
| SRRC, 48 taps | 0.10 | 329 | 0.7022% | 0.5701% |

The two runs each use 128 Gaussian samples and seed 538. MATLAB and NumPy generate different sequences. The MATLAB column comes from the original course report. The accompanying reconstruction script trims trailing zeros from the upsampled filters. Reversing each effective response is equivalent to the original parity-dependent synthesis signs after trimming. The longer SRRC design had sharper transitions and higher error on these inputs. Length and roll-off changed together, so these observations cannot isolate either effect.

A [four-channel example](matlab/orthogonal_bank.m) compares convolution and decimation against block matrix multiplication. The filter matrix satisfies AᵀA = 84I. After delay alignment and division by 84, the two implementations recover the signal to floating-point precision.

## Run the numerical checks

```sh
python -m pip install -r requirements.txt
python filter_banks.py
python plot_bank.py
python verify_matlab.py
python -m unittest -v test_banks
```

The first program tests the impulse sum, orthogonality, block equivalence and reconstruction error. It writes relative errors as fractions in `results/numpy-check.csv`. The second plots all eight responses in `results/responses.png`. The tests check the archived magnitudes, reject a deliberately altered bin, compare a recursive tree with the equivalent direct bank, check the mirrored intervals and evaluate alias cancellation for the four-channel matrix. To run MATLAB, change to the `matlab` folder and run `tree_analysis`, `orthogonal_bank` and `reconstruction` separately.

## Related course experiment

A separate five-signal multiplexing exercise used a Hilbert transformer, modulated subbands and fractional-delay filters to combine and recover speech recordings. The package covers the filter-bank experiments only. The speech files and instructor-based modulation script are outside this release.

## Attribution

The [MIT license](LICENSE) covers original code. The technical brief and graphics are outside this grant. [xlabel_pi_fractions.m](matlab/xlabel_pi_fractions.m) retains Michael Heinz’s 2024 MIT license and copyright notice.

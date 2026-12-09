# Speaker reference curves (digitized)

## `v30-8ohm-onaxis-digitized.csv`

On-axis sound pressure level of the Celestion Vintage 30, 8 ohm version, 20 Hz to 20 kHz, 39 points. Input to
`cabgen fit-breakup --curve` for the `v30-style-fitted` preset (`presets/speakers/v30-style-fitted.json`).

### Source

- Celestion response chart T3903, "Vintage 30, 8 ohm". Image at
  https://celestion.com/wp-content/uploads/2019/09/T3903-Vintage-30-copy.jpg, linked from the product page
  https://celestion.com/product/vintage-30/. Retrieved 2026-12-08.
- Only our own numbers are in this folder. The chart image and Celestion's product PDFs are not committed and must
  not be added here.

### Digitization

- Read by eye from the printed curve on the chart's logarithmic frequency axis, one value per printed frequency.
  No software digitizer, no calibration of the image, no second reader.
- Uncertainty is the reader's estimate for each point: **±1.5 dB below 5 kHz, ±3 dB above 5 kHz**. These are not
  Celestion's tolerances.
- The 2 kHz to 3 kHz peak (about 106 dB at 2.3 kHz) and the 5 kHz to 8 kHz fall-off are read at the same
  uncertainty as the rest of the curve.

### Assumed conditions (not printed on the chart)

- The chart states neither the input level nor the measurement distance. **ASSUMED:** 2.83 V terminal drive into the
  8 ohm nominal load (1 W), 1 m on axis, reported as dB SPL re 20 µPa.
- The fit uses the same assumption: `--baffle iec --distance 1 --volts 2.83`.
- A different level or distance shifts the whole curve. The fit has no free level offset (Bl and Re are not fitted),
  so a wrong assumption appears as a residual, not as a corrected offset.

### What the file is not

- Magnitude only. No phase, no impedance, no harmonics, no off-axis data.
- Not a Thiele-Small set. The six Celestion and distributor V30 sources checked print Fs 75 Hz and a DC resistance of
  7.3 Ω or 12.9 Ω, without pairing either with the 8 Ω or 16 Ω rating. The 7.3 Ω with 8 Ω pairing used here is therefore
  an assumption. They do not print Le, L2, R2, Qms, Qes, Qts, Vas, Mms, Cms, Bl, Sd or Xmax, so the preset's electrical
  and motor values are assumptions, not sourced data. Le, L2 and R2 start from a fit to the G12H impedance curve in
  Celestion's voice-coil test-bench article (its Figure 16, fit A, Re 12.17 Ω), scaled by 7.3 / 12.17. That fit is not
  committed to this repository.

### Format

- Lines starting with `#` are comments. The first non-comment line is the header `frequency_Hz,level_dB_SPL`.
  Every row has two comma-separated fields. The reader is `readMeasurementCsv` (`core/src/io/wav.cpp`).

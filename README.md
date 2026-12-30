# Blot

A reproducible tool for Western blot densitometry with built-in quality control. Blot is used through a graphical interface, with a command-line tool for scripting.

Blot turns a blot image into a quantified, analysis-ready workbook and a set of figures. It applies the same background subtraction, lane integration and ratio to every lane, so the readout no longer depends on where a region of interest was drawn by hand. It flags saturated and undetectable bands, never counts an untested band as zero, corrects grouped comparisons for multiple testing, and writes a numbered legend and a results paragraph for each figure. It can read blots directly from a PowerPoint figure, and it separates a fused multi-panel composite into its panels automatically.

Blot is used through a graphical interface: a pre-built Windows application that opens in a local web browser, where a blot image or a PowerPoint figure is loaded and quantified interactively, with nothing to install. This repository is the open reference implementation behind that application, and it documents the same pipeline as a command-line tool for scripting and batch use. The graphical interface and the command line run the identical pipeline and produce identical output from the same configuration.

## Installation

Requires Python 3.9 or later.

```
git clone https://github.com/sasufi1317-coder/blot
cd blot
pip install -r requirements.txt
```

Dependencies: numpy, scipy, pillow, matplotlib, openpyxl, python-pptx.

## Quick start

Quantify the bundled six-lane example:

```
python blot_pipeline.py run example_data/example_config.json --out my_results
```

This writes the Prism-ready workbook (`Quant_PrismReady.xlsx`), the quantified panel, the log2 fold-change heatmap, the overlay used to confirm the lanes, a numbered legend for each figure, and an auto-written results paragraph. Expected outputs for the example are in `example_data/expected_outputs/`.

Check the whole chain on synthetic data of known composition:

```
python blot_pipeline.py selftest --out selftest_out
```

## Commands

- `run config.json --out DIR` quantify a prepared configuration.
- `init image.png --lanes N --out config.json` write a starter configuration for an image.
- `single target.png --control-image actin.png --lanes "..." --ref LANE --name NAME --out DIR` quantify one target strip against one loading-control strip that shares the same lanes.
- `auto figure.pptx --out DIR` rebuild a single clean stacked panel as one aligned image, read the strip and lane names from the slide, and quantify in one step.
- `deck figure.pptx --out DIR` handle a fused multi-panel composite: separate it into panels automatically, find the lanes within each panel from the loading-control row, and quantify each panel against its own control.
- `extract figure.pptx OUTDIR` pull every blot strip out of a PowerPoint deck, grouped shapes included.
- `selftest --out DIR` run the built-in validation on synthetic data.

## Method

The grey image `g(x, y)` in `[0, 255]` is inverted to `v = 255 - g`, a local background is subtracted as a low percentile of each strip, and each lane is integrated over a fixed window centred on the lane, with the lane centres refined on the loading-control strip. The target signal is divided by the loading control and expressed relative to a named reference lane. Each band is measured three times, with three background and window settings, which record the stability of the reading and are not biological replicates. A band whose window reaches the black point is flagged as saturated; a band that does not rise above the local background is undetectable and is not counted, and a lane whose loading control is undetectable is excluded from that metric rather than read as zero. For biological inference, independent experiments are supplied as grouped panels and compared with a Welch t-test corrected by the Benjamini-Hochberg procedure over the tests actually run. The definitions and the equations are given in full in the accompanying article.

## Validation

On a synthetic blot of known composition the recovered fold changes are monotonic in the planted amounts (Pearson r = 0.99, log-log slope 0.91), and the planted saturated band, undetectable target and failed loading control are each detected. On a public blot quantified independently by a separate densitometry tool, Blot reproduces the per-lane values to Pearson r = 0.996 while additionally flagging the saturated lanes the other tool reported without comment.

## Limitations

The readout is quantitative only within the linear range of the detector; saturated bands are flagged but cannot be recovered. The method assumes reasonably aligned lanes and uses a single loading control per panel. Biological inference should be drawn from grouped independent experiments rather than from the three technical measurements of a band.

## Citation

Sufi SA, Mondal S, Syed GH. Blot: a reproducible pipeline for Western blot densitometry with built-in quality control. SoftwareX (under review); 2026.

## License

MIT License. See `LICENSE`.

## Contact

S. A. Sufi, Institute of Life Sciences, Bhubaneswar, India. shamim@ils.res.in

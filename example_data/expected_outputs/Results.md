# Results (auto-written)

Example blot, six lanes (control, three treatments, two references).

Target / Loading, fold over control. Signal was quantified in 6 lanes as Target over Loading, each lane relative to Ctrl. The lowest signal was in lane T3, at 55 percent of Ctrl, and the highest in lane T2, at 2.38-fold. No band was flagged by quality control.

These are three technical measurements of one blot and describe how stable the densitometry is; for biological significance, load independent experiments as grouped panels and read the Welch test and the Benjamini-Hochberg q in the Summary sheet.

## Methods

Band intensities were quantified from the blot images with the blot pipeline. Each image was inverted so that a darker band gave a higher value, a local background was subtracted as a low percentile of each strip, and each lane was integrated in a fixed window centred on the lane, with lane centres refined on the loading-control strip. Every band was measured three times, with three background and window settings, and checked for saturation and for detectability. The target signal was divided by the loading control and expressed relative to the reference lane. A lane whose loading control was undetectable was excluded from that metric rather than counted as zero. Where independent experiments were grouped, lanes were tested against the reference with a Welch t-test and corrected across the tests actually run by the Benjamini-Hochberg procedure.

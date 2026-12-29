QX  |  SIMAX Section 4  |  Examples 4.1 to 4.6

The numerical review is complete. No rerun is needed to inspect the results.
Open Comparison.html for the individual values and the figure coordinates.

Optional MATLAB R2024b checks
-----------------------------
Extract the ZIP. Use the folder containing check_section4.m as the MATLAB
Current Folder. Keep the private, reference and paper subfolders in place.

To check the supplied records without recomputing the experiments, enter

    check_section4

To make a separate numerical run without drawing the figure, enter

    folder = run_laa(false);
    check_section4(folder)

To include the graph in a new run, use run_laa(true) in place of
run_laa(false). For Table 1 and Figure 1 alone use run_qx_check(true).
The original drivers write files under qx_check_results in the current
folder and replace files of the same name there. Use a fresh extraction
if that folder already holds results you wish to keep.

The paper folder records the printed values in QX-SIMAX.tex. Each table
uses the order of the corresponding reference CSV. The leading columns
identify the case and use unrounded parameter values. The radius file
contains half of one unit in the last printed place for each result.
Figure 1 uses ten significant digits with trailing zeros suppressed.
The checker uses these fixed values. It does not parse future TeX edits.

Contents and provenance
-----------------------
run_laa.m, run_qx_check.m, private/ and reference/ are unchanged copies
from the earlier QX-LAA-Complete.zip supplement. Its table layout matches
the Section 4 in QX-Section3.zip, SIAM/QX-SIMAX.tex. No paper is replaced.
The new comparison function and report are specific to that version.
The .m files passed static syntax checking. This review used the saved
reference records and independent calculations. MATLAB R2024b was not
available for a fresh execution of the .m files here.

Table 1 uses model 1 for left, 2 for right and 3 for simultaneous.
Table 2 uses kind 1 for friction and 2 for temperature.
Table 3 uses matrix 1 for the forward and 2 for the backward operator.
The weak Q estimate there uses three admissible scalings. Table 1 uses I.
Table 4 lists absolute errors. Table 5 lists relative errors.
The last two rows of prediction.csv contain NaN for unavailable strong
additive bounds and ratios. The sufficient condition fails in those rows.
Small finite-difference gaps may change between runs. Use the unrounded
values for all comparisons and check each signed margin before rounding.

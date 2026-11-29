Recorded NCF1B internal-event regression from the first real-sample Perl baseline.

The six PSL alignments contain multiple left and right matches on chr7. The
legacy artificial-contig policy retains a right-side anchor flag across later
left matches within the target hit. Clearing that flag per pair incorrectly
drops this two-read event. FASTA and PSL match both implementations byte for byte;
expected breakpoints and sequence come from the frozen Perl raw internal row.
This fixture contains assembled sequence and alignments, with no read names.

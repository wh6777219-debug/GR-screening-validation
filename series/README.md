# Derived molecular dynamics measurements

Run `python -B verify_series.py` from this directory with Python 3.9 or
later. The script reads the three CSVs with the standard library and
checks the sampling times, energy identities, matched snapshots and
selected reported results. It exits with a nonzero status on failure.

ZINC000012213607 is the candidate. FF denotes fluticasone furoate.
Runs 1, 2 and 3 identify the independent 100 ns simulations for each
ligand. Time is measured in ns from the start of production. The CSVs
contain derived quantities only. Recalculation from atomic coordinates
would require separate trajectory files.

## Fig. 7

`fig7.csv` contains 60,000 measurements at intervals of 0.01 ns.
Each row records the all-atom RMSD of the complex in angstroms after
protein C-alpha alignment, the number of direct protein-ligand hydrogen
bonds, and the number of distinct protein heavy atoms within 4.0 angstroms
of any ligand heavy atom. To reproduce the smoothed traces, average
the current observation and up to 50 observations on each side within
one run. Use only available observations near each end. The final-window
statistics use the 2,000 unsmoothed observations after 80 ns through
100 ns. For the occupancy of any direct hydrogen bond, count a frame
once if its hydrogen bond count is positive.

## Endpoint and entropy estimates

`endpoints.csv` contains 12,000 records. Each run has 1,000 snapshots
per method at 0.1 ns intervals. All energy columns use kcal/mol. The
endpoint estimate combines the gas and solvation terms. The nonpolar
and polar terms comprise solvation. A value of 1 in `late_subset`
selects 100 time points from 80.2 to 100 ns at 0.2 ns intervals.
A value of 1 in `matched_nma` selects 20 time points from 5 to 100 ns
at 5 ns intervals.

`nma.csv` contains the 120 matched snapshots, one row per ligand,
run and time. The endpoint index starts at 1 for the 0.1 ns snapshot.
GB and PB denote MM-GBSA and MM-PBSA. Add the total minus-T-delta-S
term in kcal/mol at 298.15 K to each corresponding endpoint estimate.
The values retain the original FF run 1 receptor result at 90 ns.
The stricter convergence check reported in Methods S4 is a separate
sensitivity analysis.

Gas energies and total entropy corrections use the reported totals.
Component sums can differ slightly at the stored precision. The check
allows 0.0005 kcal/mol for the gas term and 0.001 kcal/mol for the
entropy correction. It uses 0.0000001 for other numerical identities.
Compute each run mean first. Weight the three runs equally, use the
sample standard deviation across runs, and subtract the FF mean from
the candidate mean for each energy comparison.

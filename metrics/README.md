# Molecular dynamics summary checks

Run `python -B verify_md.py` in this folder with Python 3.9 or later.
The script reads three CSV files using only the standard library. A failed
check returns a nonzero exit status.

The tables contain derived statistics for ZINC000012213607 and fluticasone
furoate (FF). Each ligand has three independent 100 ns production runs.
The script calculates summaries within runs and then weights R1, R2 and R3
equally. It uses sample standard deviations across runs with divisor 2.
These data support checks of selected numerical results. Reconstructing
time traces, structures or individual frames requires additional source data.

## Structural measurements

`md_windows.csv` covers Fig. 7 and selected measurements in Fig. 8 and
Tables S6 and S14a. Each row covers an interval open on the left and
closed on the right. Each 20 ns interval has 2,000 frames at 10 ps spacing.
The full-run mean of the five window means uses their equal frame counts.

- RMSD columns give mean complex all-atom and ligand heavy-atom deviations
  in angstroms (A) after fitting protein C-alpha atoms. Ligand RMSD uses
  the same four-decimal frame measurements as Table S14a.
- Divide each sum by the frame count to obtain the number of direct
  protein-ligand hydrogen bonds or distinct contacting protein heavy atoms
  per frame. Contacts use a minimum heavy-atom distance of at most 4.0 A.
- Divide a column ending in `_frames` by the total frames and multiply by
  100 to obtain percent occupancy. Frames with several direct hydrogen
  bonds count once in the any-bond column. Residue contacts and specific
  hydrogen bonds are distinct measurements.
- The Asn564 column uses bond 1 in Table S6 for each ligand. The Tyr735
  column uses bond 5 for the candidate and bond 14 for FF. Fig. 8 highlights
  the candidate's Asn564 bond in R1 and R2 and its Tyr735 bond in R3.
  The highlighted FF bond is to Asn564 in all runs.

`md_ring_contacts.csv` gives final-window counts for the candidate in
Table S14c. Both candidate benzene rings must make hydrophobic contacts
in the same frame. The joint count also requires the highlighted amide
hydrogen bond in that frame. Phe623 and Leu732 counts refer to the
3-methylbenzoyl ring. Blank cells indicate that these residue-specific
counts are supplied only at 4.0 A.

## Energy estimates

`md_energies.csv` gives run means in kcal/mol for Tables S7 to S9b
and the sensitivity analysis in Methods S4.

| Field prefix | Sampling per run |
| --- | --- |
| full | 1,000 snapshots at 0.1 ns intervals from 0.1 to 100 ns |
| late | 100 snapshots at 0.2 ns intervals from 80.2 to 100 ns |
| matched | 20 snapshots at 5 ns intervals from 5 to 100 ns |

Add the mean minus-T-delta-S term to the matched endpoint mean for each
run. Both components use identical snapshots. The sensitivity column changes
only the 90 ns receptor entropy in FF R1 after tighter minimization.
The original and revised receptor entropies are 9545.443 and 9555.202
cal/mol/K. At 298.15 K, their difference changes the FF R1 mean correction
by (9555.202 - 9545.443) times 298.15 divided by 1,000 and then by 20.
Reported differences always subtract the FF mean from the candidate mean.

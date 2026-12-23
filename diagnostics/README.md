# Numerical checks for screening, docking and prediction results

Run `python -B verify_diagnostics.py` from this folder with Python 3.9 or later. The script uses the standard library and reads only the adjacent CSV files. It raises an error if a reported check fails.

All CSV cells below the header are numeric. The keys are ranks or local node numbers. The tables omit database identifiers, structures, coordinates, individual external assay records and source file locations. They allow recalculation of summary statistics from derived outputs. Repeating the original searches, structural calculations or prediction runs requires their inputs and software.

## Reading the keys

- Conformation 1 is the antagonist-bound form and conformation 2 is the agonist-bound form. In docking tables, runs 1, 2 and 3 correspond to random seeds 20261003, 20261004 and 20261005.
- The initial pool contains 2,692 compounds. `baseline_rank` precedes neighborhood reranking. `initial_consensus_rank` follows that step. Its first 100 positions define the fixed set for refined docking.
- Within those 100, `final_rank` is the final consensus rank. Rank 27 is the candidate and rank 7 is the reference. The QSAR ranks in these files refer to this fixed set. They cannot be used to reconstruct the independently selected QSAR list in Figure 5A.
- `evidence_group` equals 1 for prior direct binding records, 2 for mechanistic annotations only and 0 for all remaining cases. A zero does not establish inactivity.

## Ranking and chemical neighborhoods

| Figure | File | Interpretation |
| --- | --- | --- |
| 5B | `F5B_rank_changes.csv` | QSAR rank minus final rank for the 59 compounds with evidence. Positive gains indicate an improvement. |
| S5a | `S5_pairs.csv` | Each row is a pair of baseline ranks. Both directional estimates use the orientation A minus B. The suffix denotes the conformation. The last two fields are binary. A reversal is counted only for qualifying pairs. |
| S5a,c | `S5_initial_ranks.csv` | Gain is baseline rank minus initial consensus rank. Status 0 means no qualifying neighbor, 1 means consistent order and 2 means a reversal with at least one qualifying neighbor. |
| S5d | `S5_fixed_ranks.csv` | Refined baseline rank minus final rank gives the local rank gain. |
| S5b, S6a | `S6_local_ranks.csv` | Node 0 is the candidate. Nodes 1–7 correspond to N1–N7. Each node has a centered relative score and rank for each conformation. Percentiles are fractions. |
| S6a,b | `S6_similarities.csv` | The 28 distinct unordered pairs define the symmetric similarity matrix with a unit diagonal. A qualifying pair is an edge. Structure drawings are outside the numerical checks. |

The consistency test assigns a zero sign to magnitudes at or below 10⁻⁶. Both input orders must give the same sign in each conformation. The local fit check uses the 11 accepted edges and verifies that the scores sum to zero and the residuals satisfy the least-squares normal equations.

## Docking and interaction reproducibility

| Figure | File | Interpretation |
| --- | --- | --- |
| S7 | `S7_redocking.csv` | Protocol 1 is rapid docking and 2 is refined docking. The table distinguishes the top-scoring pose from the minimum-RMSD pose. RMSD is in angstroms. |
| S8 | `S8_docking.csv` | Three scores in kcal/mol per compound and conformation. The intersection and union sizes for run pairs 12, 13 and 23 yield three Jaccard values. Their arithmetic mean measures fingerprint reproducibility. |
| 6, S9, S10 | `F6_S9_S10_contacts.csv` | The 34 residue and interaction combinations are deduplicated within each run. Interaction 1 is a hydrogen bond, 2 is a hydrophobic contact and 3 is aromatic stacking. Run columns indicate presence with 1 or absence with 0. Run 1 gives the representative contacts. |
| 6 | `F6_geometry.csv` | Centroid distance and plane angle for the representative aromatic stacking interaction. These reported measurements are checked against the contact assignment. Coordinates are excluded. |

## Predicted properties

- `S13A_S14_distributions.csv` contains six toxicity scores, molecular weight in g/mol, the number of Lipinski violations and QED, plus the evidence group. Each compound contributes once. The score threshold of 0.50 identifies predictions for follow-up. It does not establish toxicity.
- `S13B_predictions.csv` contains all 41 model outputs per compound, including out-of-range predictions without clipping. The 31 classification scores from AMES through hERG are on the 0–1 scale. The remaining ten endpoints use the units below, in column order.
- `S13B_flags.csv` records 1 for each out-of-range value and 0 otherwise. These four columns cover the endpoints with at least one flag. The script checks all 41 endpoints using the recorded bounds. Unbounded outputs are checked for finiteness.

| Output | Units or scale | Recorded range |
| --- | --- | --- |
| Caco2 | log10 of apparent permeability in cm/s | Unbounded |
| clearance_hepatocyte | µL/min per million cells | Nonnegative |
| clearance_microsome | µL/min/mg | Nonnegative |
| half_life | h | Nonnegative |
| hydration_energy | kcal/mol | Unbounded |
| LD50 | log of the reciprocal of the dose expressed in mol/kg | Unbounded |
| lipophilicity | Log ratio | Unbounded |
| protein_binding | Percent | 0–100 |
| solubility | Log of the concentration in mol/L | Unbounded |
| VDss | L/kg | Nonnegative |

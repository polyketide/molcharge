# molcharge

Net charge versus pH, ionisable sites with pKa, and the isoelectric point of a small molecule, from a SMILES string.
Runs locally and offline; the SMILES never leaves the machine.

The engine is the [Dimorphite-DL](https://github.com/durrantlab/dimorphite_dl) 2.1.0 rule table (65 patterns for
ionisable groups, each with a mean pKa and its standard deviation) combined as an independent-site Henderson–Hasselbalch
sum. Every result names the engine, its version and the SHA-256 of the rule table, because a predicted pKa is a
function of the molecule *and* the method.

## Install

```bash
pip install git+https://github.com/polyketide/molcharge
```

Requires Python ≥ 3.10. Dependencies: `dimorphite-dl==2.1.0` (pinned: the self-test gates
check values of its rule table, and the table-order change below uses one of its private methods) and RDKit.
`matplotlib` is optional (PNG output; an SVG is always written):
`pip install "molcharge[plot] @ git+https://github.com/polyketide/molcharge"`.

## Use

```bash
molcharge --smiles "NCC(=O)O" --at 7.4            # glycine: site table, pI, Z at pH 7.4, coarse curve
molcharge --smiles "NCC(=O)O" --out glycine       # writes glycine.json, .csv, .svg (+ .png)
molcharge-props --smiles "CC(=O)Oc1ccccc1C(=O)O" --with-charge   # RDKit descriptors + pI and Z
molcharge --selftest                               # 18 gates, about one second
```

`molcharge-props --selftest` and `molcharge-validate --selftest` check the other two modules; `pytest` runs all three
(`pip install "molcharge[test] @ git+…"`).

```python
from molcharge import compute
r = compute("NCC(=O)O", at=[7.4])
blk = r["engines"]["dimorphite"]
blk["pI"], blk["z_at"][0]          # isoelectric point; Z with its ±σ band at pH 7.4
blk["sites"]                       # one entry per ionisable site: atom_idx, moiety, kind (acid/base), pka, sigma
```

## Method

    Z(pH) = q0 + Σ_base 1/(1 + 10^(pH − pKa)) − Σ_acid 1/(1 + 10^(pKa − pH))

`q0` is the permanent formal charge (sulfonium, quaternary ammonium). The `z_lo`/`z_hi` band shifts every pKa by
±σ of its moiety (`--precision` scales it). The curve is monotone non-increasing, so the pI, when one exists in the
range, is unique and is found by bisection.

Two corrections are applied over calling Dimorphite-DL directly, and one guard is kept. Each has a self-test gate.

1. **No silent truncation.** Dimorphite-DL stops at 50 sites per pattern by default: a chain with 61 aliphatic N
   comes back with 50 base sites. The cap is raised to 1000, and reaching it is reported in the output.
2. **Rule-table order.** Dimorphite-DL matches patterns in file order and protects every matched atom. The pattern
   for a phosphoramidate or phosphonate monoester, P(=O)(OR)(X)–OH, comes after the amide, aniline and amine
   patterns. When the N on P also carries a carbon, those patterns take the N first and the P–OH is lost; the N is
   then read as an amine or a weak acid. Here that pattern is matched immediately after its sibling `Phosphonate`.
   Agrocin 84 (InChIKey `FIMRCGIHIAIVOL-LQIBLKNOSA-N`) moves from Z(7.4) = −0.995 to −1.996, in line with its two
   phosphoramidate P–O⁻ groups, and `CNP(=O)(O)OC` from +0.85 to −1.00. A missing pattern raises an error rather
   than falling back to the original order.
3. **Guard: one site per site.** Dimorphite-DL 2.0.2 returned one record per SMARTS hit, so a tertiary amine N was
   counted once per C–N bond (triethylamine read Z(7.4) = +2.56) and phosphoric acid got six terms for two
   ionisations. 2.1.0 returns one record per site, and on 10,727 public molecules the merge step here removes
   nothing. It stays as a guard and is tested on records copied from 2.0.2's output.

## Validation

Measured with `molcharge-validate` against experimental data that is **not** redistributed here (fetch it yourself,
point `MOLCHARGE_DATA_DIR` at it, and check each dataset's licence): the IUPAC Digitized pKa Dataset (Zheng & Lafontant-Joseph),
high-confidence file, release v2.3e (doi:10.5281/zenodo.21533589; all releases doi:10.5281/zenodo.7236452; CC BY-NC 4.0,
reproduced by permission of IUPAC; `molcharge-validate` reports which release it read, by MD5; the numbers below are identical on release v2.4,
doi:10.5281/zenodo.22878440), and the SAMPL6 pKa challenge measurements. Nucleotide literature
values ship in `reference_literature.json` with a note on what was checked: its one DOI resolves and agrees with
Crossref, PubMed and the publisher page on title, journal, volume, pages and year; the Alberty pK is traced to
Alberty & Goldberg, Biochemistry 31, 10610 (1992), at I = 0.25 M, and the
ATP values at I = 0.1 M to Sigel et al., Inorg. Chem. 26, 2149 (1987); no value was re-checked against the full texts.

`molcharge-validate` looks for these file names in `MOLCHARGE_DATA_DIR` (default `./data`) and skips a set whose
files are absent, so check the first lines of the report (`IUPAC release:` and `Data:`) for what was found:

    iupac_high-confidence_v2_3.csv             # or ..._v2_4.csv: the highest-numbered one present is read
    sampl6_pKa_experimental_values.csv
    sampl6_molecule_ID_and_SMILES.norm.csv     # SAMPL6 molecule ID → SMILES table

Reproduce the table with `molcharge-validate --out report` (writes `report.json` and `report.md`).

| reference set | n | result |
|---|---|---|
| IUPAC, curve level (median 20–30 °C macro pKa → reference Z(pH)) | 23 molecules | median \|ΔZ(7.4)\| 0.065; median max \|ΔZ\| 0.716; median \|ΔpI\| 0.535 |
| IUPAC + literature, pKa read-off | 43 pKa | RMSE 1.705 |
| SAMPL6, pKa read-off | 31 pKa (24 molecules) | RMSE 2.446, MAE 1.606 |
| ATP / ADP / AMP literature pKa | 7 pKa | RMSE 0.248; Z(7.4) −3.89 / −2.89 / −1.89 |
| secondary/tertiary amines, amides, sulfonamides, imides (IUPAC, reported separately) | 19 molecules | median \|ΔZ(7.4)\| 0.001; pKa RMSE 1.295 |

The last row is a coverage panel. It was added under Dimorphite-DL 2.0.2, when removing the duplicate records
described in (3) left every headline number unchanged because the headline sets contain no secondary or tertiary
amines. Read-off RMSE does not detect double counting (duplicated terms can put a crossing nearer the true pKa);
|ΔZ| does.

## Changes from 0.1.0 (Dimorphite-DL 2.0.2 → 2.1.0)

molcharge 0.1.0 used Dimorphite-DL 2.0.2. Version 2.1.0 (October 2026) rewrote the rule table: primary, secondary
and tertiary alkylamines get their own pKa (10.55, 11.02, 10.28; one shared 8.16 before), unactivated phenol 10.09
(7.07 before), primary sulfonamides 10.16 (7.92 before), an N9-substituted adenine is one base at 3.99, and
carbamate or N-acyl nitrogens are no longer read as amines. Measured on 2026-12-05 with the same RDKit (2026.3.3;
identical under 2026.9.3) and the same data (IUPAC v2.3e, SAMPL6):

| | 0.1.0 (Dimorphite-DL 2.0.2) | 0.2.0 (2.1.0) |
|---|---|---|
| IUPAC curves, median \|ΔZ(7.4)\| | 0.133 | 0.065 (6 of 23 molecules better, none worse) |
| coverage panel, median \|ΔZ(7.4)\| / pKa RMSE | 0.148 / 2.105 | 0.001 / 1.295 |
| IUPAC + literature pKa RMSE | 1.627 | 1.705 |
| SAMPL6 pKa RMSE / MAE | 1.274 / 0.994 | 2.446 / 1.606 (5 molecules worse, 2 better, of 24) |
| nucleotide pKa RMSE | 0.177 | 0.248 |

Charge curves are closer to experiment; pKa read-off against SAMPL6 is worse. The five SAMPL6 molecules that got
worse all carry an N-(hetero)aryl amide whose N–H is measured at pKa 9–12. 2.0.2 put every amide N–H at 12.0, close
enough for the nearest-crossing read-off; 2.1.0 puts carboxamides at 15.1, outside the 0–14 window, so the measured
value is paired with a distant crossing. The charge at pH 7.4 is unaffected. Of 10,727 public molecules (IUPAC
high-confidence + SAMPL6), 8,910 keep their Z(7.4) within 0.01 and 975 move by more than 0.5.

## Limitations

- **Rule-table pKa, not per-molecule predictions.** σ is 0.1–0.4 for the new specific classes and still 2–3 pKa
  units for the generic ones; read the band.
- **Generic amine fallback.** An amine that matches no specific class keeps the generic 8.16 ± 2.52: α-amino acids
  (glycine) and piperazine, for example. Piperazine reads Z(7.4) = +1.70 where its measured pKa (5.55, 9.81) give
  about +1.0.
- **Amide N–H.** Every carboxamide is 15.1. N-(hetero)aryl amides measured at 9–12 therefore have no inflection in
  the 0–14 window (see the SAMPL6 note above).
- **Sulfonamides.** A sulfonamide that misses the primary class falls back to 7.92: sulfanilamide (measured 10.4)
  reads Z(7.4) = −0.23.
- **Aromatic N.** A pyridine-type N is a base at 4.35 ± 2.07 whatever the ring: imidazole reads 4.35 against a
  measured 6.95, an error of 0.33 in Z at pH 7.4. Free purines still carry several such sites.
- **Sites that share atoms within one pattern.** Dimorphite-DL 2.1.0 keeps the first hit only, so a barbiturate or
  a diacylhydrazine reports one of its two N–H (38 ring-imide N–H sites are dropped this way across the 10,727
  molecules).
- **Reduced nicotinamide** (1,4-dihydropyridine N-glycoside, as in NADH) is read as an aliphatic amine, about
  +0.85 at pH 7.4, although that N does not protonate.
- **Not modelled:** coupled sites (zwitterions, polyphosphates), tautomers, temperature and ionic strength (25 °C,
  I = 0 assumed), and N–H deprotonation of phosphoramidates.
- For anything that matters, list the ionisable groups by hand and treat the output as a starting point. A
  computed pKa does not replace a measured one.

## Citation

If you use this, cite Dimorphite-DL: Ropp, P. J. et al. *J. Cheminform.* **11**, 14 (2019),
doi:10.1186/s13321-019-0336-9.

## Licence

Apache-2.0. See `LICENSE` and `NOTICE`.

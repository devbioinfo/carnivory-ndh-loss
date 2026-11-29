# Changelog

## v1.0.2 (2026-11-30)
- Plastome lengths in `taxa_phylo311.csv` and `len311.csv` now match the GenBank records actually analysed for all 311 taxa (44 lengths had been taken from other records of the same species). Plastome-length PGLS refitted: +1.17 kb per intact *ndh* gene (P = 1.0 × 10⁻⁵, n = 310); carnivory × *ndh* interaction P = 0.37 (Fig. 6d).
- `ndh_state` column in `phaseC_traits_cov311.csv` corrected to the ≥3-gene rule used by every analysis (9 taxa with 1–2 non-functional genes changed from lost to intact; now 101 lost, 209 intact, 1 unresolved). Analyses recompute the state from the gene calls, so no result changes.
- Added the new *Triantha occidentalis* plastome assembly and *Byblis gigantea* plastid transcript sequences (`data/plastomes/new_sequences/`).
- Figures: ICS v2024/12 boundaries (base Cretaceous 143.1 Ma, base Neogene 23.04 Ma); Fig. 2b title; Fig. 3c shows *Byblis* in grey as "ndh state undetermined" (origin of carnivory only; excluded from ordering probabilities) and rounds probabilities half-up; Fig. 4c annotation; Fig. 5a in-image citation removed and Fig. 5c wording; loss-clade names in Fig. 6a and Extended Data Fig. 7b; Extended Data Fig. 5b method label; Extended Data Fig. 10 legend spacing.

## v1.0.1 (2026-11-18)
- Corrected plastome lengths for the 16 aquatic/wetland habitat controls, which had been entered as 150,000 bp placeholders; values now match their GenBank records (`data/plastomes/taxa_phylo311.csv`, `results/traits/len311.csv`).
- Refitted the plastome-length PGLS (Fig. 6d): +1.12 kb per intact *ndh* gene (P = 1.4 × 10⁻⁵, n = 310 taxa with resolved *ndh* calls); carnivory × *ndh* interaction P = 0.30. Fig. 6 and `scripts/figures/ed8.py` updated.
- Fig. 3a: fixed overlapping annotation text.

## v1.0.0 (2026-11-18)
- Initial release accompanying the submitted manuscript.

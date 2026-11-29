# New sequences produced in this study

| File | Content | Source data |
|---|---|---|
| `triantha.fa`, `TRIOCC_ERR8268345.gb` | *Triantha occidentalis* plastome assembly (GetOrganelle v1.8.0.1) and its homology-transferred annotation | ENA run ERR8268345 |
| `byblis_tx.fa`, `BYBGIG_TX.gb` | *Byblis gigantea* plastid transcript contigs (rnaSPAdes, SPAdes 4.0.0) and the derived gene records used for the *ndh* calls | RNA-seq runs ERR2040557 and SRR12034798 |

`genbank_tpa_submission/` holds the files for the GenBank TPA:assembly submission of the *Triantha* plastome (FASTA with source modifiers and a five-column feature table; made with `scripts/plastome/make_tpa.py`). The accession number will be added here and in the article when issued. The *Byblis* contigs are fragmentary single-gene pieces and are archived here and on Zenodo.

*Roridula gorgonias* read checks used ERR9230052 and SRR11696609 (junction counts) with ERR2040504 and SRR27829008 as additional datasets (see `data/verification/Roridula_verification`).

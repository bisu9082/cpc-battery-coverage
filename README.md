# Coverage limits of the standard permeation test batteries for chemical protective clothing

Supporting data and code. Sources retrieved 2026-12-23; analysis as of 2026-12-24.

## What is here and what is not

Standards lists and public chemical structures carry no redistribution restriction, so
everything derived from them is deposited in full. Manufacturer permeation tables are
third-party documents. They are not redistributed. `source_manifest.csv` gives, for each
source document, its URL, retrieval date, SHA-256 checksum and size, and the code that
extracts the records is in `code/`. The 32 fabric-agent pairs are deposited because they
are few and each is traceable to a single table entry.

## data/

| File | Contents |
|---|---|
| smiles_all.json, smiles_panel.json | structures resolved from CAS numbers (NCI CADD resolver) |
| manual_structures.json | four structures assigned by hand where the resolver returned nothing |
| fgroups.json | the 22 functional-group patterns and group membership of battery and agents |
| coverage.json | battery-referenced nearest-neighbour distances and threshold |
| scope423.csv | element and group audit of the 385 charted chemicals |
| itf25_high.json, tic_pfas.json | the ITF-25 high-hazard tier and the PFAS set |
| tic_audit.csv, pfas_audit.csv | audit of those two sets |
| coverage_sensitivity.json | the audit repeated with 14 further patterns |
| table1.csv, table2.csv | Tables 1 and 2 of the article |
| agents_interval.csv | the 32 fabric-agent pairs with test regime, horizon and censoring |
| agent_predictions.csv | model predictions and domain distances for the 12 Kappler agent pairs |

## code/

`chem.py` holds the single structure-handling rule used throughout. For the element and
group audit a substance is taken as supplied, counterions included, with hydrogens
explicit; structures RDKit will not sanitise are parsed without sanitisation. For
model descriptors the largest fragment is used.

`fetch_all.py`, `parse_dupont_guide.py`, `parse_kappler.py` and `build_dataset.py` retrieve the
source documents and extract the permeation records from them. `k_clean.py` builds the Kappler set and excludes rows labelled as liquid penetration.
`aft.py` fits the Weibull model, `aft_sensitivity.py` repeats it across penalties, and
`coverage_sensitivity.py` repeats the audit with the wider vocabulary, with unit checks
for each added pattern. `F1.py` to `F5.py` draw the figures.

Python 3.13, RDKit 2026.09, pandas 2.3, NumPy 2.5, scikit-learn 1.9, lifelines 0.30.

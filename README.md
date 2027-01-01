# Coverage limits of the standard permeation test batteries for chemical protective clothing

Supporting data and code. Sources retrieved 2026-12-23; structures checked against the EPA CompTox Chemicals Dashboard on 2026-12-31.

## Version 1.0.2

Two functional-group patterns were corrected. The ether pattern no longer matches the alkoxy
oxygen of an ester, and the nitro pattern now matches the charge-separated form in which nitro
groups are stored, so that nitrobenzene in the battery registers as a nitro compound. The
battery therefore holds 13 of the 22 patterns. No result changed: 123 of 385 charted chemicals
outside the battery (81 element only, 29 group only, 13 both), 226 under the wider vocabulary.
The censoring-aware breakthrough fraction is now one minus the Turnbull nonparametric
maximum-likelihood estimate of the survival function (`interval_fit.py`), which reduces to the
Kaplan-Meier estimate where no pair is interval-censored. `agents_audit.py` writes Table 1
from the shared rule in `chem.py`, and `test_patterns.py` checks all 22 patterns. A re-fit at another
penalty no longer overwrites `agent_eval.json`. `coverage.py`, `interval_fit.py`, `interval_results.json`,
`agent_eval.json` and `smiles_cir.json`, on which other scripts depend, are now included.

## Version 1.0.1

Every structure was checked against an independent record. Eight structures returned by
the CAS resolver were replaced (six salts or hydrates of the named compound, two phosphorus
acids returned in a charged form), and six chart entries whose printed name and printed CAS
number identify different substances now follow the name. Distinct CAS numbers: 421.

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
| structure_corrections.json | structures that override resolver output, with the reason |
| name_cas_conflicts.csv | chart entries whose printed name and CAS number disagree, and the CAS number used |
| structure_check.csv | result of the check of every structure and chart name against the CompTox Dashboard |
| comptox_cas_check.json, comptox_name_check.json | cached Dashboard responses behind that check |
| fgroups.json | elements and functional groups of the battery and of each agent (written by agents_audit.py) |
| coverage.json | battery-referenced nearest-neighbour distances and threshold |
| scope423.csv | element and group audit of the 385 charted chemicals |
| itf25_high.json, tic_pfas.json | the ITF-25 high-hazard tier and the PFAS set |
| tic_audit.csv, pfas_audit.csv | audit of those two sets |
| coverage_sensitivity.json | the audit repeated with 14 further patterns |
| table1.csv, table2.csv | Tables 1 and 2 of the article |
| agents_interval.csv | the 32 fabric-agent pairs with test regime, horizon and censoring |
| interval_results.json | naive and censoring-aware breakthrough fractions at fixed horizons |
| agent_eval.json | per-pair evaluation of the model on the 12 Kappler agent pairs |
| smiles_cir.json | structures used for the model descriptors |
| agent_predictions.csv | model predictions and domain distances for the 12 Kappler agent pairs |

## code/

`chem.py` holds the single structure-handling rule used throughout. For the element and
group audit a substance is taken as supplied, counterions included, with hydrogens
explicit; structures RDKit will not sanitise are parsed without sanitisation. For
model descriptors the largest fragment is used.

`fetch_all.py`, `parse_dupont_guide.py`, `parse_kappler.py` and `build_dataset.py` retrieve the
source documents and extract the permeation records from them; `reconcile_cas.py` then applies
`name_cas_conflicts.csv`. `verify_structures.py` repeats the check against the CompTox Dashboard.
`make_si.py` writes the supplementary tables from the data. `k_clean.py` builds the Kappler set and excludes rows labelled as liquid penetration.
`coverage.py` lists the batteries and the agents. `test_patterns.py` runs each of the 22 patterns on
molecules that should and should not match. `interval_fit.py` computes the Turnbull estimate.
`aft.py` fits the Weibull model, `aft_sensitivity.py` repeats it across penalties, and
`coverage_sensitivity.py` repeats the audit with the wider vocabulary, with unit checks
for each added pattern. `F1.py` to `F5.py` draw the figures.

## Running it

Run every script from the repository root, for example `python code/agents_audit.py`.
These run from the deposited data alone: `test_patterns.py`, `coverage2.py`, `agents_audit.py`,
`coverage_sensitivity.py`, `interval_fit.py`, `F1.py`, `F2_censoring.py`, `F4_model.py` and
`F5.py`; figures are written to the working directory. The remaining scripts need the manufacturer
records, which are rebuilt from the source documents by `fetch_all.py`, the two parsers,
`build_dataset.py` and `reconcile_cas.py`.

Python 3.13, RDKit 2026.09, pandas 2.3, NumPy 2.5, scikit-learn 1.9, lifelines 0.30.

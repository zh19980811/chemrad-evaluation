# ChemRad Benchmark Evaluation

This repository contains the ChemRad Benchmark scoring tools for optical chemical structure recognition. Evaluation records are hosted in the [ChemRad Benchmark dataset repository](https://huggingface.co/datasets/DUTAOZHANG/ChemRad-Benchmark). Access to that repository is managed separately.

## Setup and usage

Use a Python environment that supports the pinned RDKit and SmilesPE versions.

```sh
python -m pip install -r requirements.txt
python evaluate_primary.py examples/reference.csv examples/predictions.csv
python evaluate_structural.py examples/reference.csv examples/predictions.csv
python evaluate_attributes.py examples/reference.csv examples/predictions.csv
```

The input manifest has columns `sample_id,reference_smiles`. The prediction file has columns `sample_id,prediction`. Supply already extracted SMILES and run each script separately for each fixed scoring subset. IDs must be unique, and prediction IDs must belong to the manifest. Missing prediction IDs count as failed predictions. Use namespaced IDs when pooling records across subsets. The examples are small synthetic inputs.

## Primary metrics

| Metric | Calculation | Denominator |
| --- | --- | --- |
| Canonical Exact | Equality of RDKit canonical isomeric SMILES. This retains atom isotope labels and stereochemistry. | All manifest records |
| Validity | Whether RDKit parses the nonempty prediction. | All manifest records |
| Tanimoto | Mean Tanimoto similarity of radius-2, 2,048-bit Morgan fingerprints with chirality disabled. | Pairs where both SMILES parse |

Exact and Validity are reported as percentages. Tanimoto is reported on a 0–1 scale. The evaluator reports the eligible pair count. The fingerprint configuration here is the verified protocol described in the manuscript. Some inherited historical Tanimoto rows have independently documented or unverified settings.

## Supplementary structural metrics

Five component scores are averaged over parseable references with applicable attributes. Invalid predictions score zero on those records. Graph uses Morgan fingerprint Tanimoto. Atom uses weighted Jaccard on element counts, with weights of 1 for C/H/N/O, 2 for F/P/S/Cl/Br/I/B/Si/Se, and 3 otherwise. Bond uses unweighted Jaccard on bond-type counts. Formula checks equality of RDKit molecular formula strings. Stereo uses unweighted Jaccard on the RDKit stereochemistry signature and applies only to references with a nonempty signature. Atom and Bond are count comparisons.

The four supplementary Exact rates follow the archived [MolSight evaluator](https://github.com/hustvl/MolSight/blob/main/evaluate.py), with R-group normalization and the historical nonempty string fallback. Graph Exact uses a non-isomeric representation that omits isotope labels and stereochemistry. Stereo Exact, Chiral Exact, and Cis/trans Exact check full normalized structure matches on reference subsets containing any stereo marker, atom chirality markers, and double-bond direction markers, respectively. The structural evaluator returns all nine scores as fractions with their denominators. Exact measures also include matched counts. A zero denominator produces a null score.

## Attribute diagnostics and aggregation

Run the attribute evaluator on the deduplicated structural-analysis population for manuscript comparisons. The isotope and charge composition diagnostics compare multisets of element–mass-number and element–formal-charge pairs. Compare within the corresponding reference-defined subset. For parseable original mismatches, the attribute-removal diagnostic removes isotope labels or stereochemistry from both structures and tests canonical equality. Divide each diagnostic count by the full applicable reference subset. Report invalid predictions separately.

For a dataset-level macro-average, average the individual dataset scores with equal weights over datasets with a positive denominator for that metric. Keep PubChem 300 and PubChem 2746 as two contributors to the specialized macro-average. For the separate combined PubChem headline Canonical Exact, add the two exact counts and divide by their combined record count.


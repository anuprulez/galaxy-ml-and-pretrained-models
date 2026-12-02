"""Verify row alignment, frozen labels, split separation, SQL parity and ML usability."""
import argparse
import json
from pathlib import Path
import sqlite3

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import average_precision_score, balanced_accuracy_score, roc_auc_score

from download_data import ROOT, sha256


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results", type=Path, default=ROOT / "results/cisplatin_1005")
    args = p.parse_args()
    out = args.results
    audit = json.loads((out / "audit.json").read_text())
    for line in (out / "checksums.sha256").read_text().splitlines():
        digest, relative = line.split("  ", 1)
        assert sha256(out / relative) == digest, relative
    tables = {s: pd.read_csv(out / f"{s}_ml.tsv.gz", sep="\t", float_precision="round_trip") for s in ["train", "test"]}
    meta = {s: pd.read_csv(out / f"{s}_metadata.tsv", sep="\t", float_precision="round_trip") for s in tables}
    assert tables['train'].columns.equals(tables['test'].columns)
    assert tables['train'].columns[-1] == 'sensitive'
    assert len(tables['train'].columns) == audit['gene_features'] + 1
    assert set(meta['train'].sample_id).isdisjoint(meta['test'].sample_id)
    assert set(meta['train'].group_id).isdisjoint(meta['test'].group_id)
    cutoff = audit['label_rule']['cutoff']
    for split, table in tables.items():
        assert len(table) == len(meta[split])
        assert set(table.sensitive) == {0, 1}
        assert np.isfinite(table.to_numpy()).all()
        assert np.array_equal(table.sensitive, meta[split].sensitive)
        assert np.array_equal(table.sensitive, (meta[split].AUC <= cutoff).astype(int))
        assert not {'sample_id', 'AUC', 'LN_IC50', 'split', 'DRUG_ID', 'group_id'} & set(table.columns)
    all_data = pd.read_csv(out / 'all_labeled.tsv.gz', sep='\t', float_precision='round_trip').set_index('sample_id')
    assert all_data.index.is_unique
    for split in tables:
        np.testing.assert_array_equal(all_data.loc[meta[split].sample_id].to_numpy(), tables[split].to_numpy())
    # Execute the exact SQL shipped for Galaxy Query Tabular, independently of numpy.
    db = sqlite3.connect(':memory:')
    responses = pd.read_csv(out / 'steps/05_matched_responses_with_split.tsv', sep='\t', float_precision='round_trip')
    responses.to_sql('t1', db, index=False)
    sql = (ROOT / 'galaxy_sql/06_waterfall_labels.sql').read_text()
    sql_result = pd.read_sql_query(sql, db)
    expected = pd.concat(list(meta.values())).set_index('sample_id').loc[sql_result.sample_id]
    assert np.array_equal(sql_result.sensitive, expected.sensitive)
    assert np.isclose(sql_result.cutoff.iloc[0], cutoff, rtol=0, atol=1e-14)
    # A small smoke fit checks that the exported numeric tables can train/predict.
    # These are descriptive hold-out metrics, not a tuned or clinically validated model.
    model = RandomForestClassifier(n_estimators=20, max_depth=5, class_weight='balanced',
                                   random_state=42, n_jobs=2)
    model.fit(tables['train'].iloc[:, :-1], tables['train'].sensitive)
    probabilities = model.predict_proba(tables['test'].iloc[:, :-1])[:, 1]
    y = tables['test'].sensitive
    report = {'checks': 'passed: checksums, finite numeric values, ID/row alignment, disjoint patient groups, frozen cutoff, SQL/Python parity, ML fit/predict',
              'train_samples': len(tables['train']), 'test_samples': len(tables['test']),
              'gene_features': audit['gene_features'], 'sql_cutoff': float(sql_result.cutoff.iloc[0]),
              'smoke_model': 'RandomForestClassifier, 20 trees, max_depth=5, class_weight=balanced, seed=42',
              'smoke_test_auroc': roc_auc_score(y, probabilities),
              'smoke_test_average_precision': average_precision_score(y, probabilities),
              'smoke_test_balanced_accuracy': balanced_accuracy_score(y, probabilities >= 0.5),
              'test_sensitive_prevalence': float(y.mean()),
              'caution': 'Untuned smoke test only; do not use repeated evaluation on this test set for model selection.'}
    (out / 'verification.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()

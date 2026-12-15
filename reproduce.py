"""Recompute the manuscript statistics from Supplementary Data 1–3 (standard library)."""
import csv
import json
import random
from collections import Counter, defaultdict
from pathlib import Path


def _unweighted_kappa(pairs):
    size = len(pairs)
    first = Counter(left for left, _ in pairs)
    second = Counter(right for _, right in pairs)
    agreement = sum(left == right for left, right in pairs)
    chance = sum(count * second[label] for label, count in first.items()) / size**2
    if chance == 1:
        return None
    return (agreement / size - chance) / (1 - chance)


def _study_clustered_bootstrap_ci(pairs_by_study, studies, resamples=10000, seed=42):
    rng = random.Random(seed)
    boots = []
    n_studies = len(studies)
    for _ in range(resamples):
        sampled = rng.choices(studies, k=n_studies)
        bp = [pair for study in sampled for pair in pairs_by_study[study]]
        k = _unweighted_kappa(bp)
        if k is not None:
            boots.append(k)
    boots.sort()
    lo = boots[int(0.025 * len(boots))]
    hi = boots[int(0.975 * len(boots))]
    return [round(lo, 3), round(hi, 3)]


def calculate(directory):
    def load(name):
        with (directory / name).open(encoding='utf-8-sig', newline='') as handle:
            return list(csv.DictReader(handle))
    studies = load('Supplementary_Data_1_studies.csv')
    relations = load('Supplementary_Data_2_relations.csv')
    scores = load('Supplementary_Data_3_assessments.csv')
    fields = ['Family', 'Design', 'Reporting', 'Role', 'Self_correction']
    study_ids = {row['Study_ID'] for row in studies}
    sorted_studies = sorted(study_ids)
    relation_ids = {row['Relation_ID'] for row in relations}
    rel_to_study = {row['Relation_ID']: row['Study_ID'] for row in relations}
    assert len(studies) == len(study_ids) == len({row['DOI'].lower() for row in studies}) == 40
    assert len(relations) == len(relation_ids) == 52
    assert {row['Study_ID'] for row in relations} == study_ids
    assert len(scores) == 260 and {(row['Relation_ID'], row['Field']) for row in scores} == {(relation, field) for relation in relation_ids for field in fields}
    categories = {
        'Family': {'Contribution attribution', 'Validation reference', 'External transfer', 'Operating function'},
        'Design': {'aligned', 'partly aligned', 'extends beyond retained test'},
        'Reporting': {'bounded', 'extends beyond evidence', 'indeterminate'},
        'Role': {'boundary', 'diagnostic', 'direct'},
        'Self_correction': {'yes', 'no'},
    }
    assert all(row[key] in categories[row['Field']] for row in scores for key in ('A', 'B', 'Classification'))
    classified = defaultdict(dict)
    output = {}
    for field in fields:
        rows = [row for row in scores if row['Field'] == field]
        for row in rows:
            classified[row['Relation_ID']][field] = row['Classification']
        pairs = [(row['A'], row['B']) for row in rows]
        pairs_by_study = defaultdict(list)
        for row in rows:
            pairs_by_study[rel_to_study[row['Relation_ID']]].append((row['A'], row['B']))
        size = len(pairs)
        first = Counter(left for left, right in pairs)
        second = Counter(right for left, right in pairs)
        agreement = sum(left == right for left, right in pairs)
        chance = sum(count * second[label] for label, count in first.items()) / size**2
        kappa = (agreement / size - chance) / (1 - chance) if chance != 1 else None
        ci_95 = _study_clustered_bootstrap_ci(pairs_by_study, sorted_studies, resamples=10000, seed=42)
        output[field] = dict(
            n=size,
            agree=agreement,
            excluded=len(rows) - size,
            A_margin=dict(first),
            B_margin=dict(second),
            p_e=chance,
            kappa=kappa,
            kappa_ci_95=ci_95,
            classification_counts=dict(Counter(row['Classification'] for row in rows)),
        )
    output['kappa_ci_method'] = {
        'method': 'study_clustered_percentile_bootstrap',
        'clusters': len(sorted_studies),
        'resamples': 10000,
        'seed': 42,
    }
    cross = Counter((row['Design'], row['Reporting']) for row in classified.values())
    output['cross'] = [dict(Design=design, Reporting=reporting, n=count) for (design, reporting), count in sorted(cross.items())]
    family_reporting = Counter((row['Family'], row['Reporting']) for row in classified.values())
    output['family_reporting'] = [
        dict(Family=family, Reporting=reporting, n=count)
        for (family, reporting), count in sorted(family_reporting.items())
    ]
    reporting_rows = [row for row in scores if row['Field'] == 'Reporting']
    disagreements = [
        row for row in reporting_rows
        if row['A'] != row['B']
    ]
    a_family = {row['Relation_ID']: row['A'] for row in scores if row['Field'] == 'Family'}
    a_family_counts = {
        family: {'beyond': 0, 'evaluable': 0}
        for family in sorted(set(a_family.values()))
    }
    b_family = {row['Relation_ID']: row['B'] for row in scores if row['Field'] == 'Family'}
    b_family_counts = {
        family: {'beyond': 0, 'evaluable': 0}
        for family in sorted(set(b_family.values()))
    }
    for row in reporting_rows:
        a_counts = a_family_counts[a_family[row['Relation_ID']]]
        a_counts['evaluable'] += 1
        if row['A'] == 'extends beyond evidence':
            a_counts['beyond'] += 1
        b_counts = b_family_counts[b_family[row['Relation_ID']]]
        b_counts['evaluable'] += 1
        if row['B'] == 'extends beyond evidence':
            b_counts['beyond'] += 1
    output['reporting_assessments'] = {
        'A_family_counts': a_family_counts,
        'A_counts': dict(Counter(row['A'] for row in reporting_rows)),
        'A_evaluable': len(reporting_rows),
        'B_family_counts': b_family_counts,
        'B_counts': dict(Counter(row['B'] for row in reporting_rows)),
        'B_evaluable': len(reporting_rows),
        'paired_disagreements': [
            {key: row[key] for key in ('Relation_ID', 'A', 'B', 'Classification')}
            for row in disagreements
        ],
    }
    output['self_correction_yes_reporting'] = dict(Counter(
        row['Reporting'] for row in classified.values() if row['Self_correction'] == 'yes'
    ))
    self_disagreements = [
        row for row in scores if row['Field'] == 'Self_correction'
        and row['A'] != row['B']
    ]
    output['self_correction_disagreements'] = [
        {key: row[key] for key in ('Relation_ID', 'A', 'B', 'Classification')}
        for row in self_disagreements
    ]
    output['study_multiplicity'] = dict(Counter(Counter(row['Study_ID'] for row in relations).values()))
    return json.loads(json.dumps(output))


if __name__ == '__main__':
    directory = Path(__file__).resolve().parent
    actual = calculate(directory)
    expected = json.loads((directory / 'statistics.json').read_text(encoding='utf-8'))
    expected['cross'].sort(key=lambda row: (row['Design'], row['Reporting']))
    assert actual == expected, 'The calculated results differ from statistics.json.'
    print('Verified: 40 studies, 52 relations, 260 paired fields, five agreement estimates with study-clustered 95% CIs, and the Design, Family and assessor summaries for Reporting.')

#!/usr/bin/env python3
"""Verify numerical consistency of the experimental results."""
import csv
import itertools
import math
from pathlib import Path

RESULTS = Path(__file__).resolve().parents[1] / 'results'
PAIRS = ('FJM_XSP', 'DLJP_YPS')
RADII = (300, 1000, 3000)


def rows(name):
    with (RESULTS / name).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def check(condition, message):
    if not condition:
        raise ValueError(message)


def close(a, b, label, abs_tol=1e-6):
    check(math.isclose(float(a), float(b), rel_tol=1e-10, abs_tol=abs_tol),
          f'{label}: {a} != {b}')


def main():
    lengths = {}
    g1 = {}
    for pair in PAIRS:
        records = rows(f'G1_{pair}.csv')
        check(len(records) == 3, f'{pair}: expected three G1 scenarios')
        eqs = [int(row['equivalent_distance_m']) for row in records]
        check(eqs == [0, 1000, 5000], f'{pair}: incorrect scenario sequence')
        for row in records:
            eq = int(row['equivalent_distance_m'])
            k = float(row['kappa'])
            base = float(row['base_cost'])
            total = float(row['total_cost'])
            n = int(row['crossing_edges'])
            close(k, 3.10 * eq, f'{pair} E{eq}: kappa')
            close(total, base + k * n, f'{pair} E{eq}: total cost')
            check(base > 0 and n >= 0 and float(row['length_m']) > 0,
                  f'{pair} E{eq}: invalid metrics')
            check(row['near_window_boundary'] == 'False', f'{pair} E{eq}: boundary flag')
            lengths[pair, f'E{eq}'] = float(row['length_m'])
            g1[pair, eq] = row
        # Necessary consistency properties of optimal routes on one fixed graph.
        for a, b in zip(records, records[1:]):
            check(float(b['base_cost']) >= float(a['base_cost']), f'{pair}: base costs not monotone')
            check(float(b['total_cost']) >= float(a['total_cost']), f'{pair}: total costs not monotone')
            check(int(b['crossing_edges']) <= int(a['crossing_edges']), f'{pair}: flags not monotone')
        # Every selected solution must beat or tie the other archived solutions
        # when evaluated under its own penalty.
        for a in records:
            for b in records:
                alt = float(b['base_cost']) + float(a['kappa']) * int(b['crossing_edges'])
                check(float(a['total_cost']) <= alt + 1e-6, f'{pair}: inconsistent G1 objective')
    qa = {r['metric']: r['value'] for r in rows('R0_QA_FJM_XSP.csv')}
    close(qa['route_length_m'], g1['FJM_XSP', 0]['length_m'], 'R0/E0 length')
    close(qa['route_cost'], g1['FJM_XSP', 0]['total_cost'], 'R0/E0 cost')
    check(qa['epsg'] == '32648' and qa['near_artificial_boundary'] == 'False', 'R0 QA flags')
    check(qa['nonpositive_finite_cells'] == '0', 'R0 nonpositive cells')
    check(int(qa['visited_nodes']) == int(g1['FJM_XSP', 0]['visited_nodes']), 'R0/E0 visited nodes')

    route_rows = rows('route_lengths.csv')
    check(len(route_rows) == 8, 'Expected eight ArcGIS route-length rows')
    routes = {(r['pair'], r['scenario']): r for r in route_rows}
    check(set(routes) == set(itertools.product(PAIRS, ('B0', 'RX5', 'Sminus', 'Splus'))), 'ArcGIS scenarios')
    for (pair, scenario), row in routes.items():
        length = float(row['length_m'])
        check(length > 0, 'Nonpositive ArcGIS length')
        lengths[pair, scenario] = length
        if scenario != 'B0':
            b = float(routes[pair, 'B0']['length_m'])
            check(row['reference_scenario'] == 'B0', 'Incorrect ArcGIS reference')
            close(row['change_from_reference_pct'], 100 * (length / b - 1), f'{pair} {scenario}: length change')

    for name, scenarios, overlap_file, area_file in (
        ('River', ('E0', 'E1000', 'E5000'), 'G1_Buffer_Overlap.csv', 'G1_Frequency_Areas.csv'),
        ('Slope', ('B0', 'Sminus', 'Splus'), 'S_Corridor_Overlap.csv', 'S_Corridor_Frequency_Areas.csv'),
    ):
        overlap = rows(overlap_file)
        expected = {(p, r, a, b) for p in PAIRS for r in RADII for a, b in itertools.combinations(scenarios, 2)}
        actual = {(r['pair'], int(r['buffer_m']), r['scenario_a'], r['scenario_b']) for r in overlap}
        check(len(overlap) == len(expected) and actual == expected, f'{name}: overlap row coverage')
        for row in overlap:
            p, a, b = row['pair'], row['scenario_a'], row['scenario_b']
            close(row['length_a_m'], lengths[p, a], f'{p} {a}: length')
            close(row['length_b_m'], lengths[p, b], f'{p} {b}: length')
            f1, f2 = [float(row[k]) for k in ('fraction_a_within_buffer_b', 'fraction_b_within_buffer_a')]
            check(0 <= f1 <= 1 and 0 <= f2 <= 1, 'Overlap fractions outside [0,1]')
            close(row['symmetric_overlap'], (f1 + f2) / 2, f'{name}: symmetric overlap', abs_tol=1e-10)
        for p in PAIRS:
            for a, b in itertools.combinations(scenarios, 2):
                vals = sorted((int(r['buffer_m']), float(r['symmetric_overlap'])) for r in overlap
                              if (r['pair'], r['scenario_a'], r['scenario_b']) == (p, a, b))
                check(all(y[1] + 1e-10 >= x[1] for x, y in zip(vals, vals[1:])), 'Overlap decreases with radius')
        area = rows(area_file)
        values = {(r['pair'], int(r['buffer_m']), int(r['number_of_scenarios'])): float(r['area_km2']) for r in area}
        check(len(area) == 18 and set(values) == set(itertools.product(PAIRS, RADII, (1, 2, 3))), f'{name}: area row coverage')
        for p in PAIRS:
            for radius in RADII:
                a1, a2, a3 = [values[p, radius, n] for n in (1, 2, 3)]
                check(min(a1, a2, a3) >= 0 and a1 + a2 + a3 > 0, 'Invalid recurrence area')
                print(f'{name:5} {p} {radius:4} m: triple/union = {100*a3/(a1+a2+a3):.2f}%')
    print('PASS: archived numerical results are internally consistent.')


if __name__ == '__main__':
    main()

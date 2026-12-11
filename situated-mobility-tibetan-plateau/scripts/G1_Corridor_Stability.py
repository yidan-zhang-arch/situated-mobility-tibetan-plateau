# -*- coding: utf-8 -*-
"""G1 corridor stability, ArcGIS Pro arcpy only. Does not modify inputs."""
import arcpy
import csv
import os
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
EXPERIMENTS = Path(os.environ.get('JAMT_EXPERIMENTS_DIR', str(REPO / 'work' / 'JAMT_Experiments'))).expanduser().resolve()
ROOT = EXPERIMENTS / 'R_Crossing'
PAIRS = ('FJM_XSP', 'DLJP_YPS')
SCENARIOS = ('E0', 'E1000', 'E5000')
RADII_M = (300, 1000, 3000)
OUT = ROOT / 'Corridor_Stability'
GDB = str(OUT / 'G1_Stability.gdb')
CSV = OUT / 'G1_Buffer_Overlap.csv'
SUMMARY = OUT / 'G1_Frequency_Areas.csv'


def line_length(feature):
    return sum(row[0].length for row in arcpy.da.SearchCursor(feature, ['SHAPE@']) if row[0])


def main():
    arcpy.env.overwriteOutput = True
    OUT.mkdir(parents=True, exist_ok=True)
    if not arcpy.Exists(GDB):
        arcpy.management.CreateFileGDB(str(OUT), 'G1_Stability.gdb')
    records, areas = [], []
    for pair in PAIRS:
        paths = {}
        for scenario in SCENARIOS:
            shp = ROOT / pair / 'output' / ('G1_LCP_' + pair + '_' + scenario + '.shp')
            if not arcpy.Exists(str(shp)):
                raise FileNotFoundError(str(shp))
            desc = arcpy.Describe(str(shp))
            if desc.shapeType != 'Polyline':
                raise ValueError('Expected Polyline: ' + str(shp))
            sr = desc.spatialReference
            if sr is None or sr.factoryCode != 32648:
                raise ValueError('Expected EPSG:32648: ' + str(shp))
            if int(arcpy.management.GetCount(str(shp))[0]) != 1:
                raise ValueError('Expected exactly one route: ' + str(shp))
            if line_length(str(shp)) <= 0:
                raise ValueError('Route has no usable geometry: ' + str(shp))
            paths[scenario] = str(shp)
        print('\nPAIR:', pair, flush=True)
        for radius in RADII_M:
            buffers = {}
            for scenario in SCENARIOS:
                name = '{}_B{}_{}'.format(pair, radius, scenario)
                buf = os.path.join(GDB, name)
                arcpy.analysis.Buffer(paths[scenario], buf, '{} Meters'.format(radius),
                                      'FULL', 'ROUND', 'ALL', None, 'PLANAR')
                buffers[scenario] = buf
            for i, a in enumerate(SCENARIOS):
                for b in SCENARIOS[i+1:]:
                    clip_a = os.path.join(GDB, '{}_C{}_{}_{}'.format(pair, radius, a, b))
                    clip_b = os.path.join(GDB, '{}_C{}_{}_{}'.format(pair, radius, b, a))
                    arcpy.analysis.PairwiseClip(paths[a], buffers[b], clip_a)
                    arcpy.analysis.PairwiseClip(paths[b], buffers[a], clip_b)
                    len_a, len_b = line_length(paths[a]), line_length(paths[b])
                    cov_a = min(1.0, line_length(clip_a) / len_a)
                    cov_b = min(1.0, line_length(clip_b) / len_b)
                    records.append([pair, radius, a, b, len_a, len_b, cov_a, cov_b,
                                    (cov_a + cov_b) / 2])
                    print(' radius={} {} vs {} overlap={:.4f}'.format(radius, a, b, (cov_a+cov_b)/2), flush=True)
                    arcpy.management.Delete(clip_a)
                    arcpy.management.Delete(clip_b)
            # Polygon union of three buffers, output features carry FID_<input> fields.
            # Each polygon gets a count 1..3 indicating how many scenarios cover it.
            union_fc = os.path.join(GDB, '{}_Frequency_{}m'.format(pair, radius))
            arcpy.analysis.Union([buffers[s] for s in SCENARIOS], union_fc, 'ALL', None, 'NO_GAPS')
            fields = [f.name for f in arcpy.ListFields(union_fc) if f.name.upper().startswith('FID_')]
            if len(fields) != 3:
                raise RuntimeError('Expected 3 FID fields in union, got: ' + str(fields))
            arcpy.management.AddField(union_fc, 'N_SCENARIOS', 'SHORT')
            totals = {1: 0.0, 2: 0.0, 3: 0.0}
            zero_count = 0
            with arcpy.da.UpdateCursor(union_fc, fields + ['N_SCENARIOS', 'SHAPE@AREA']) as cursor:
                for row in cursor:
                    count = sum(int(x) >= 0 for x in row[:3] if x is not None)
                    if count == 0:
                        zero_count += 1
                        row[3] = 0
                        cursor.updateRow(row)
                        continue
                    if count not in totals:
                        raise RuntimeError('Unexpected union coverage count: {}'.format(count))
                    row[3] = count
                    totals[count] += float(row[4]) / 1e6
                    cursor.updateRow(row)
            if zero_count:
                layer = 'zero_coverage_temp'
                arcpy.management.MakeFeatureLayer(union_fc, layer, 'N_SCENARIOS = 0')
                arcpy.management.DeleteFeatures(layer)
                arcpy.management.Delete(layer)
                print(' removed zero-coverage gap polygons:', zero_count, flush=True)
            for count in (1, 2, 3):
                areas.append([pair, radius, count, totals[count]])
            print(' area km2 by frequency:', totals, flush=True)
    with open(CSV, 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.writer(f)
        w.writerow(['pair','buffer_m','scenario_a','scenario_b','length_a_m','length_b_m',
                    'fraction_a_within_buffer_b','fraction_b_within_buffer_a','symmetric_overlap'])
        w.writerows(records)
    with open(SUMMARY, 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.writer(f)
        w.writerow(['pair','buffer_m','number_of_scenarios','area_km2'])
        w.writerows(areas)
    print('\nDONE\n', CSV, '\n', SUMMARY, '\n', GDB, flush=True)


if __name__ == '__main__':
    main()

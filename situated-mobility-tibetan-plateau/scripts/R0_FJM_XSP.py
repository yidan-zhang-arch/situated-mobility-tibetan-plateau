#!/usr/bin/env python
# R0 FJM-XSP: input QA and implicit 8-neighbour Dijkstra, ArcPy + NumPy only.
# Run with ArcGIS Pro Python Command Prompt: python R0_FJM_XSP.py
import os, sys, math, json, csv, heapq, traceback
from pathlib import Path
import numpy as np
import arcpy

REPO = Path(__file__).resolve().parents[1]
EXPERIMENTS = Path(os.environ.get('JAMT_EXPERIMENTS_DIR', str(REPO / 'work' / 'JAMT_Experiments'))).expanduser().resolve()
ROOT = EXPERIMENTS / 'R_Crossing' / 'FJM_XSP'
INPUT = ROOT / 'input'
OUTPUT = ROOT / 'output'
DEBUG = ROOT / 'debug'
RASTER = INPUT / 'B0_CostSurface_AHP_Masked.tif'
SOURCE = INPUT / 'Fujiamen_UTM48N.shp'
DEST = INPUT / 'Xishanping_UTM48N.shp'
# Search starts with this margin beyond the source/destination bounding box (metres).
INITIAL_MARGIN_M = 30000.0
# Re-run in larger windows until solution is interior, or entire raster is used.
MAX_EXPANSIONS = 6
# Maximum number of cells in the local search window.
MAX_WINDOW_CELLS = 12000000
# A buffer of 2 cells between path and artificial window boundary is required.
BOUNDARY_GUARD_CELLS = 2

arcpy.env.overwriteOutput = True


def save_json(path, data):
    with open(path, 'w', encoding='utf-8') as f:
        json.dump(data, f, ensure_ascii=False, indent=2, default=str)


def point_info(path, raster_sr):
    d = arcpy.Describe(str(path))
    if d.shapeType != 'Point':
        raise ValueError(f'Not a point feature: {path}')
    if d.spatialReference.factoryCode != raster_sr.factoryCode:
        raise ValueError(f'CRS mismatch: {path}: {d.spatialReference.factoryCode} vs {raster_sr.factoryCode}')
    with arcpy.da.SearchCursor(str(path), ['SHAPE@XY']) as cur:
        coords = list(cur)
    if len(coords) != 1:
        raise ValueError(f'Expected exactly one point in {path}, got {len(coords)}')
    return tuple(float(z) for z in coords[0][0])


def index_for_xy(x, y, xmin, ymax, dx, dy, ncols, nrows):
    col = math.floor((x - xmin) / dx)
    row = math.floor((ymax - y) / dy)
    if not (0 <= row < nrows and 0 <= col < ncols):
        raise ValueError(f'Point outside raster: {(x, y)} -> {(row, col)}')
    return row, col


def window_from_points(a, b, margin, xmin, ymax, dx, dy, ncols, nrows):
    x0 = min(a[0], b[0]) - margin
    x1 = max(a[0], b[0]) + margin
    y0 = min(a[1], b[1]) - margin
    y1 = max(a[1], b[1]) + margin
    c0 = max(0, math.floor((x0 - xmin) / dx))
    c1 = min(ncols, math.ceil((x1 - xmin) / dx))
    r0 = max(0, math.floor((ymax - y1) / dy))
    r1 = min(nrows, math.ceil((ymax - y0) / dy))
    return int(r0), int(r1), int(c0), int(c1)


def read_window(raster_path, r0, r1, c0, c1, xmin, ymax, dx, dy):
    # ArcPy RasterToNumPyArray uses lower-left cell corner, not upper-left.
    lower_left = arcpy.Point(xmin + c0 * dx, ymax - r1 * dy)
    arr = arcpy.RasterToNumPyArray(str(raster_path), lower_left, c1-c0, r1-r0, nodata_to_value=np.nan)
    return np.asarray(arr, dtype=np.float32)


def dijkstra(cost, start, end, dx, dy):
    nr, nc = cost.shape
    n = nr * nc
    valid = np.isfinite(cost) & (cost > 0)
    sr, sc = start
    er, ec = end
    if not valid[sr, sc] or not valid[er, ec]:
        raise ValueError('Source or destination is NoData / nonpositive cost')
    # float64 cumulative costs, 1D predecessor array, and heap with lazy deletion.
    dist = np.full(n, np.inf, dtype=np.float64)
    prev = np.full(n, -1, dtype=np.int32)
    start_id, end_id = sr*nc+sc, er*nc+ec
    dist[start_id] = 0.0
    heap = [(0.0, start_id)]
    offsets = [(-1,0,dy),(1,0,dy),(0,-1,dx),(0,1,dx),
               (-1,-1,math.hypot(dx,dy)),(-1,1,math.hypot(dx,dy)),
               (1,-1,math.hypot(dx,dy)),(1,1,math.hypot(dx,dy))]
    expanded = 0
    while heap:
        d, u = heapq.heappop(heap)
        if d != dist[u]:
            continue
        expanded += 1
        if u == end_id:
            break
        r, c = divmod(u, nc)
        cu = float(cost[r,c])
        for dr, dc, step in offsets:
            rr, cc = r+dr, c+dc
            if rr < 0 or cc < 0 or rr >= nr or cc >= nc or not valid[rr,cc]:
                continue
            # Prevent corner cutting: both orthogonal neighbours must be valid.
            if dr != 0 and dc != 0 and not (valid[r,cc] and valid[rr,c]):
                continue
            v = rr*nc+cc
            nd = d + 0.5*(cu + float(cost[rr,cc]))*step
            if nd < dist[v]:
                dist[v] = nd
                prev[v] = u
                heapq.heappush(heap, (nd, v))
    if not np.isfinite(dist[end_id]):
        return None, expanded, None
    route = []
    u = end_id
    while u != -1:
        route.append(divmod(int(u), nc))
        if u == start_id:
            break
        u = int(prev[u])
    if not route or route[-1] != start:
        raise RuntimeError('Predecessor chain invalid')
    route.reverse()
    return route, expanded, float(dist[end_id])


def write_polyline(route, r0, c0, xmin, ymax, dx, dy, sr, path):
    pts = arcpy.Array()
    for r, c in route:
        x = xmin + (c0+c+0.5)*dx
        y = ymax - (r0+r+0.5)*dy
        pts.add(arcpy.Point(x,y))
    geom = arcpy.Polyline(pts, sr)
    arcpy.management.CreateFeatureclass(str(path.parent), path.name, 'POLYLINE', spatial_reference=sr)
    arcpy.management.AddField(str(path), 'Cost_R0', 'DOUBLE')
    arcpy.management.AddField(str(path), 'Length_m', 'DOUBLE')
    arcpy.management.AddField(str(path), 'Cells', 'LONG')
    return geom


def main():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    DEBUG.mkdir(parents=True, exist_ok=True)
    report = {'status':'started', 'algorithm':'implicit 8-neighbour Dijkstra',
              'cost_formula':'0.5*(cost_i+cost_j)*euclidean_cell_centre_distance',
              'diagonal_rule':'both orthogonal adjacent cells must be valid',
              'input_files': {k:v.relative_to(EXPERIMENTS).as_posix() for k,v in [('raster',RASTER),('source',SOURCE),('destination',DEST)]},
              'runs':[]}
    try:
        for p in (RASTER, SOURCE, DEST):
            if not arcpy.Exists(str(p)):
                raise FileNotFoundError(str(p))
        raster = arcpy.Raster(str(RASTER))
        desc = arcpy.Describe(str(RASTER))
        sr = desc.spatialReference
        dx, dy = float(raster.meanCellWidth), float(raster.meanCellHeight)
        nr, nc = int(raster.height), int(raster.width)
        xmin, ymax = float(raster.extent.XMin), float(raster.extent.YMax)
        a, b = point_info(SOURCE,sr), point_info(DEST,sr)
        ia = index_for_xy(*a,xmin,ymax,dx,dy,nc,nr)
        ib = index_for_xy(*b,xmin,ymax,dx,dy,nc,nr)
        if ia == ib:
            raise ValueError('Source and destination occupy the same raster cell')
        report.update({'epsg':sr.factoryCode,'raster_rows':nr,'raster_cols':nc,
                       'cell_size_x_m':dx,'cell_size_y_m':dy,'extent':{'xmin':xmin,'ymax':ymax},
                       'source_xy':a,'destination_xy':b,'source_rc':ia,'destination_rc':ib,
                       'nodata_metadata':str(getattr(raster,'noDataValue',None))})
        if sr.factoryCode != 32648:
            raise ValueError(f'Unexpected raster EPSG:{sr.factoryCode}')
        if not (math.isfinite(dx) and math.isfinite(dy) and dx > 0 and dy > 0):
            raise ValueError('Invalid cell size')
        margin = INITIAL_MARGIN_M
        accepted = None
        for iteration in range(MAX_EXPANSIONS):
            r0,r1,c0,c1 = window_from_points(a,b,margin,xmin,ymax,dx,dy,nc,nr)
            ncell=(r1-r0)*(c1-c0)
            if ncell > MAX_WINDOW_CELLS:
                raise MemoryError(f'Window has {ncell:,} cells > MAX_WINDOW_CELLS={MAX_WINDOW_CELLS:,}; increase cap only after reviewing RAM. Window={(r0,r1,c0,c1)}')
            print(f'Attempt {iteration+1}: window {r1-r0}x{c1-c0} ({ncell:,} cells), margin {margin/1000:.1f} km',flush=True)
            cost = read_window(RASTER,r0,r1,c0,c1,xmin,ymax,dx,dy)
            if cost.shape != (r1-r0, c1-c0):
                raise ValueError(f'Unexpected raster window shape: {cost.shape}')
            valid = np.isfinite(cost) & (cost>0)
            run = {'iteration':iteration+1,'margin_m':margin,'window_rc':[r0,r1,c0,c1],
                   'cells':ncell,'valid_cells':int(valid.sum()),'nonpositive_finite_cells':int((np.isfinite(cost)&(cost<=0)).sum()),
                   'source_cost':float(cost[ia[0]-r0,ia[1]-c0]),
                   'destination_cost':float(cost[ib[0]-r0,ib[1]-c0])}
            if not valid[ia[0]-r0,ia[1]-c0] or not valid[ib[0]-r0,ib[1]-c0]:
                raise ValueError('An endpoint falls in invalid/no-data cost pixel')
            route, expanded, pathcost = dijkstra(cost,(ia[0]-r0,ia[1]-c0),(ib[0]-r0,ib[1]-c0),dx,dy)
            run['visited_nodes']=expanded
            run['found']=route is not None
            if route is not None:
                routearr=np.asarray(route)
                # Only artificial window edges matter; raster boundary is not artificial.
                touches=((r0>0 and routearr[:,0].min() <= BOUNDARY_GUARD_CELLS) or
                         (r1<nr and routearr[:,0].max() >= (r1-r0-1-BOUNDARY_GUARD_CELLS)) or
                         (c0>0 and routearr[:,1].min() <= BOUNDARY_GUARD_CELLS) or
                         (c1<nc and routearr[:,1].max() >= (c1-c0-1-BOUNDARY_GUARD_CELLS)))
                run.update({'path_cost':pathcost,'route_cells':len(route),'near_artificial_boundary':bool(touches)})
            report['runs'].append(run)
            save_json(DEBUG/'R0_QA_FJM_XSP.json',report)
            if route is not None and not touches:
                accepted=(route,r0,c0,pathcost,run)
                break
            margin *= 1.7
        if accepted is None:
            report['status']='BOUNDARY_WARNING: no interior route within expansion budget'
            save_json(DEBUG/'R0_QA_FJM_XSP.json',report)
            print(report['status']); return 2
        route,r0,c0,pathcost,run=accepted
        out=OUTPUT/'R0_LCP_FJM_XSP.shp'
        if arcpy.Exists(str(out)):
            arcpy.management.Delete(str(out))
        geom=write_polyline(route,r0,c0,xmin,ymax,dx,dy,sr,out)
        with arcpy.da.InsertCursor(str(out),['SHAPE@','Cost_R0','Length_m','Cells']) as cur:
            cur.insertRow((geom,pathcost,float(geom.length),len(route)))
        with open(DEBUG/'R0_QA_FJM_XSP.csv','w',newline='',encoding='utf-8-sig') as f:
            w=csv.writer(f)
            w.writerow(['metric','value'])
            for k,v in [('epsg',sr.factoryCode),('cell_size_x_m',dx),('cell_size_y_m',dy),
                        ('source_cost',run['source_cost']),('destination_cost',run['destination_cost']),
                        ('valid_cells_in_window',run['valid_cells']),('nonpositive_finite_cells',run['nonpositive_finite_cells']),
                        ('route_cells',len(route)),('route_length_m',geom.length),('route_cost',pathcost),
                        ('visited_nodes',run['visited_nodes']),('near_artificial_boundary',False)]:
                w.writerow([k,v])
        report['status']='PASS: interior route produced'
        report['output_route']=out.relative_to(EXPERIMENTS).as_posix()
        report['route_length_m']=float(geom.length)
        report['route_cost']=pathcost
        save_json(DEBUG/'R0_QA_FJM_XSP.json',report)
        print('SUCCESS',str(out),'Length_m',round(geom.length,3),'Cost',round(pathcost,3),flush=True)
        return 0
    except Exception as exc:
        report['status']='FAILED'
        report['error']=str(exc)
        report['traceback']=traceback.format_exc()
        save_json(DEBUG/'R0_QA_FJM_XSP.json',report)
        traceback.print_exc()
        return 1

if __name__=='__main__':
    sys.exit(main())

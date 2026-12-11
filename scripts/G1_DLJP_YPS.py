#!/usr/bin/env python
"""DLJP-YPS finite river-crossing-edge sensitivity model. ArcPy + NumPy.
G1 flags an edge once if any of nine sampled interior points falls in a
river-occupied fine raster cell. Flags approximate river intersections, not distinct crossing locations.
Outputs written only under DLJP_YPS/output and debug.
"""
import os, csv, heapq, json, math, traceback
from pathlib import Path
import numpy as np
import arcpy

REPO = Path(__file__).resolve().parents[1]
EXPERIMENTS = Path(os.environ.get('JAMT_EXPERIMENTS_DIR', str(REPO / 'work' / 'JAMT_Experiments'))).expanduser().resolve()
ROOT = EXPERIMENTS / 'R_Crossing' / 'DLJP_YPS'
IN=ROOT/'input'; OUT=ROOT/'output'; DBG=ROOT/'debug'
RASTER=IN/'B0_CostSurface_AHP_Masked.tif'
RIVERS=IN/'StreamFeature_5000.shp'
SOURCE=IN/'Dalijiaping_UTM48N.shp'; DEST=IN/'Yingpanshan_UTM48N.shp'
MARGIN_M=20000.; MAX_CELLS=8500000
# Added crossing cost = reference terrain cost (3.10) x equivalent metres.
EQUIV_M=(0,1000,5000)
# River centrelines are rasterized on a quarter-cell subgrid
# for movement-edge sampling.
SUBDIV=4
arcpy.env.overwriteOutput=True

def point_xy(p):
    if arcpy.Describe(str(p)).shapeType != 'Point':
        raise ValueError(f'Expected point geometry: {p}')
    with arcpy.da.SearchCursor(str(p),['SHAPE@XY']) as c: a=[v[0] for v in c]
    if len(a)!=1: raise ValueError(f'Expected one point in {p}, got {len(a)}')
    if a[0] is None or not all(math.isfinite(v) for v in a[0]):
        raise ValueError(f'Invalid point coordinates: {p}')
    return a[0]

def grid_xy(r,c,x0,ymax,dx,dy): return (x0+(c+.5)*dx, ymax-(r+.5)*dy)

def get_window(x1,y1,x2,y2,xmin,ymax,dx,dy,nc,nr):
    c0=max(0,int(math.floor((min(x1,x2)-MARGIN_M-xmin)/dx)))
    c1=min(nc,int(math.ceil((max(x1,x2)+MARGIN_M-xmin)/dx)))
    r0=max(0,int(math.floor((ymax-max(y1,y2)-MARGIN_M)/dy)))
    r1=min(nr,int(math.ceil((ymax-min(y1,y2)+MARGIN_M)/dy)))
    return r0,r1,c0,c1

def make_river_grid(bounds,dx,dy,sr):
    """Rasterize local lines in a temporary file geodatabase; return a boolean grid."""
    xmin,ymin,xmax,ymax=bounds
    arcpy.env.outputCoordinateSystem=sr
    # Rasterize via temporary file geodatabase feature class + PolylineToRaster;
    # avoid modifying input and keep raster aligned to subgrid origin.
    temp=DBG/'river_temp.gdb'
    if not arcpy.Exists(str(temp)): arcpy.management.CreateFileGDB(str(DBG),temp.name)
    clipped=str(temp/'river_local')
    if arcpy.Exists(clipped): arcpy.management.Delete(clipped)
    arcpy.management.CreateFeatureclass(str(temp),'river_local','POLYLINE',spatial_reference=sr)
    arcpy.management.AddField(clipped,'RID','LONG')
    rectangle=arcpy.Polygon(arcpy.Array([arcpy.Point(xmin,ymin),arcpy.Point(xmax,ymin),arcpy.Point(xmax,ymax),arcpy.Point(xmin,ymax)]),sr)
    inserted=0
    with arcpy.da.InsertCursor(clipped,['SHAPE@','RID']) as ic:
        with arcpy.da.SearchCursor(str(RIVERS),['SHAPE@','OID@']) as rc:
            for line,oid in rc:
                if line is None or line.pointCount==0 or line.disjoint(rectangle):continue
                part=line.intersect(rectangle,2)
                if part is not None and part.pointCount>1:
                    ic.insertRow((part,int(oid)));inserted+=1
    if not inserted: raise RuntimeError('No river lines in local window')
    river_raster=str(temp/'river_fine')
    if arcpy.Exists(river_raster): arcpy.management.Delete(river_raster)
    fine=min(dx,dy)/SUBDIV
    with arcpy.EnvManager(extent=arcpy.Extent(xmin,ymin,xmax,ymax), cellSize=fine, snapRaster=None):
        arcpy.conversion.PolylineToRaster(clipped,'RID',river_raster,'MAXIMUM_LENGTH','NONE',fine)
    arr=arcpy.RasterToNumPyArray(river_raster,nodata_to_value=-999999)
    raster=arcpy.Raster(river_raster)
    return arr!=-999999, float(raster.extent.XMin),float(raster.extent.YMax),float(raster.meanCellWidth),float(raster.meanCellHeight),inserted

def crossing_mask_for_edges(valid,r0,c0,xmin,ymax,dx,dy,fine_grid):
    """Precompute four undirected edge types, 1 means intersects a fine river cell.
    Approximation, NOT precise line/segment intersection. Stored as uint8 arrays.
    """
    river,fx,fy,fdx,fdy,_=fine_grid
    nr,nc=valid.shape
    # Sample nine interior points per edge at t = 0.05, ..., 0.95.
    # Flags indicate sampled intersections with river-occupied subgrid cells.
    masks=np.zeros((4,nr,nc),dtype=np.uint8)
    directions=[(0,1),(1,0),(1,1),(1,-1)]
    yy,xx=np.indices((nr,nc),dtype=np.int32)
    x_start=xmin+(c0+xx+.5)*dx
    y_start=ymax-(r0+yy+.5)*dy
    for k,(dr,dc) in enumerate(directions):
        target_r=yy+dr;target_c=xx+dc
        inside=(target_r>=0)&(target_r<nr)&(target_c>=0)&(target_c<nc)
        for t in np.linspace(.05,.95,9):
            px=x_start+dc*dx*t;py=y_start-dr*dy*t
            fc=np.floor((px-fx)/fdx).astype(np.int32)
            fr=np.floor((fy-py)/fdy).astype(np.int32)
            ok=(fc>=0)&(fc<river.shape[1])&(fr>=0)&(fr<river.shape[0])&inside
            rows,cols=np.where(ok)
            masks[k,rows,cols]|=river[fr[rows,cols],fc[rows,cols]]
        masks[k,~inside]=0
    return masks

def search(cost,start,goal,dx,dy,masks,kappa):
    nr,nc=cost.shape;n=nr*nc
    valid=np.isfinite(cost)&(cost>0)
    dist=np.full(n,np.inf,np.float64);prev=np.full(n,-1,np.int32)
    sid=start[0]*nc+start[1];gid=goal[0]*nc+goal[1]
    dist[sid]=0.;heap=[(0.,sid)];expanded=0
    moves=[(0,1,0,False),(0,-1,0,True),(1,0,1,False),(-1,0,1,True),
           (1,1,2,False),(-1,-1,2,True),(1,-1,3,False),(-1,1,3,True)]
    while heap:
        d,u=heapq.heappop(heap)
        if d!=dist[u]:continue
        expanded+=1
        if u==gid:break
        r,c=divmod(u,nc);cu=float(cost[r,c])
        for dr,dc,k,reverse in moves:
            rr=r+dr;cc=c+dc
            if rr<0 or cc<0 or rr>=nr or cc>=nc or not valid[rr,cc]:continue
            if dr and dc and not(valid[r,cc] and valid[rr,c]):continue
            mr,mc=(rr,cc) if reverse else (r,c)
            crossed=int(masks[k,mr,mc]);length=math.hypot(dx,dy) if dr and dc else (dx if dc else dy)
            nd=d+.5*(cu+float(cost[rr,cc]))*length+kappa*crossed
            v=rr*nc+cc
            if nd<dist[v]:dist[v]=nd;prev[v]=u;heapq.heappush(heap,(nd,v))
    if not np.isfinite(dist[gid]):raise RuntimeError('Destination unreachable')
    ids=[];u=gid
    while u!=-1:
        ids.append(u)
        if u==sid:break
        u=int(prev[u])
    ids.reverse()
    if ids[0]!=sid:raise RuntimeError('Broken predecessor chain')
    crossings=0;base=0.;length=0.
    for u,v in zip(ids[:-1],ids[1:]):
        r,c=divmod(u,nc);rr,cc=divmod(v,nc)
        dr=rr-r;dc=cc-c
        if dr==0:k=0
        elif dc==0:k=1
        elif dr==dc:k=2
        else:k=3
        rev=dr<0 or (dr==0 and dc<0)
        mr,mc=(rr,cc) if rev else (r,c)
        crossings+=int(masks[k,mr,mc]);step=math.hypot(dx,dy) if dr and dc else(dx if dc else dy)
        length+=step;base+=.5*(float(cost[r,c])+float(cost[rr,cc]))*step
    return ids,float(dist[gid]),base,length,crossings,expanded

def get_spatial_reference(path, raster_obj=None):
    """Get CRS robustly; fail with actionable diagnostics if undefined."""
    candidates = []
    if raster_obj is not None:
        try:
            candidates.append(('Raster.spatialReference', raster_obj.spatialReference))
        except (AttributeError, RuntimeError):
            pass
    try:
        candidates.append(('Describe.spatialReference', arcpy.Describe(str(path)).spatialReference))
    except (AttributeError, RuntimeError):
        pass
    for method, ref in candidates:
        if ref is not None and getattr(ref, 'name', 'Unknown') not in ('Unknown', ''):
            return ref
    raise ValueError('Undefined spatial reference for ' + str(path) +
                     '. Check its Source > Spatial Reference and .prj metadata. '
                     'Tried: ' + ', '.join(k for k, _ in candidates))


def assert_same_crs(path, expected):
    actual = get_spatial_reference(path)
    print('CRS', path.name, ':', actual.name, 'EPSG', actual.factoryCode, flush=True)
    if actual.factoryCode != expected.factoryCode:
        raise ValueError('CRS mismatch for ' + str(path) + ': ' +
                         str(actual.factoryCode) + ' vs ' + str(expected.factoryCode))


def main():
    OUT.mkdir(exist_ok=True,parents=True);DBG.mkdir(exist_ok=True,parents=True)
    report={'status':'START','method':'Fine-raster approximation of river-intersection edges','scenarios':[]}
    try:
        for p in (RASTER,RIVERS,SOURCE,DEST):
            if not p.exists(): raise FileNotFoundError(str(p))
        raster=arcpy.Raster(str(RASTER))
        sr=get_spatial_reference(RASTER, raster)
        print('CRS', RASTER.name, ':', sr.name, 'EPSG', sr.factoryCode, flush=True)
        if sr.factoryCode != 32648:
            raise ValueError('Expected EPSG:32648 for B0 raster, got '+str(sr.factoryCode))
        for p in (RIVERS,SOURCE,DEST):
            assert_same_crs(p,sr)
        dx=float(raster.meanCellWidth);dy=float(raster.meanCellHeight)
        if not (math.isfinite(dx) and math.isfinite(dy) and dx > 0 and dy > 0):
            raise ValueError('Invalid raster cell dimensions')
        if arcpy.Describe(str(RIVERS)).shapeType != 'Polyline':
            raise ValueError('Expected river polyline features')
        xmin=float(raster.extent.XMin);ymax=float(raster.extent.YMax)
        a=point_xy(SOURCE);b=point_xy(DEST)
        r0,r1,c0,c1=get_window(*a,*b,xmin,ymax,dx,dy,int(raster.width),int(raster.height))
        nr=r1-r0;nc=c1-c0
        if nr <= 0 or nc <= 0:
            raise ValueError('Empty local raster window')
        print('Local grid:',nr,'x',nc,'=',nr*nc,'cells',flush=True)
        if nr*nc>MAX_CELLS:raise MemoryError('Local window exceeds MAX_CELLS; review the memory requirement before increasing the limit.')
        lower=arcpy.Point(xmin+c0*dx,ymax-r1*dy)
        cost=np.asarray(arcpy.RasterToNumPyArray(str(RASTER),lower,nc,nr,nodata_to_value=np.nan),dtype=np.float32)
        if cost.shape != (nr, nc):
            raise ValueError(f'Unexpected raster window shape: {cost.shape}')
        valid=np.isfinite(cost)&(cost>0)
        start=(int(math.floor((ymax-a[1])/dy))-r0,int(math.floor((a[0]-xmin)/dx))-c0)
        goal=(int(math.floor((ymax-b[1])/dy))-r0,int(math.floor((b[0]-xmin)/dx))-c0)
        if not all(0 <= r < nr and 0 <= c < nc for r, c in (start, goal)):
            raise ValueError('An endpoint is outside the local raster window')
        if start == goal:
            raise ValueError('Source and destination occupy the same raster cell')
        if not(valid[start] and valid[goal]):raise ValueError('Invalid endpoint cost')
        bounds=(xmin+c0*dx,ymax-r1*dy,xmin+c1*dx,ymax-r0*dy)
        print('Window',cost.shape,'valid',int(valid.sum()),'cell sizes',dx,dy,flush=True)
        print('Rasterizing local rivers at quarter-cell resolution...',flush=True)
        fine=make_river_grid(bounds,dx,dy,sr)
        print('River features:',fine[-1],'fine raster:',fine[0].shape,flush=True)
        masks=crossing_mask_for_edges(valid,r0,c0,xmin,ymax,dx,dy,fine)
        print('Candidate crossing edges:',int(masks.sum()),flush=True)
        for eq in EQUIV_M:
            kappa=3.10*eq
            print('Running equivalent distance',eq,'m; kappa',kappa,flush=True)
            ids,total,base,length,crossings,expanded=search(cost,start,goal,dx,dy,masks,kappa)
            rows=np.asarray(ids,dtype=np.int64)//nc;cols=np.asarray(ids,dtype=np.int64)%nc
            touch=bool((rows.min()<=2 and r0>0) or (rows.max()>=nr-3 and r1<int(raster.height)) or (cols.min()<=2 and c0>0) or (cols.max()>=nc-3 and c1<int(raster.width)))
            geom=arcpy.Polyline(arcpy.Array([arcpy.Point(*grid_xy(r0+int(r),c0+int(c),xmin,ymax,dx,dy)) for r,c in zip(rows,cols)]),sr)
            name=f'G1_LCP_DLJP_YPS_E{eq}.shp';path=OUT/name
            if arcpy.Exists(str(path)):arcpy.management.Delete(str(path))
            arcpy.management.CreateFeatureclass(str(OUT),name,'POLYLINE',spatial_reference=sr)
            for field in ('TotalCost','BaseCost','Length_m','Crossings','EqDist_m'):
                arcpy.management.AddField(str(path),field,'DOUBLE')
            with arcpy.da.InsertCursor(str(path),['SHAPE@','TotalCost','BaseCost','Length_m','Crossings','EqDist_m']) as cur:
                cur.insertRow((geom,total,base,geom.length,crossings,eq))
            row={'equivalent_distance_m':eq,'kappa':kappa,'total_cost':total,'base_cost':base,'length_m':geom.length,'crossing_edges':crossings,'visited_nodes':expanded,'near_window_boundary':touch,'output':path.relative_to(EXPERIMENTS).as_posix()}
            report['scenarios'].append(row)
            print(row,flush=True)
            if touch: print('WARNING: path near artificial window boundary; expand the window before interpreting the route.',flush=True)
        report['status']=('BOUNDARY_WARNING: route near artificial window boundary' if any(r['near_window_boundary'] for r in report['scenarios']) else 'SUCCESS')
    except Exception as exc:
        report['status']='FAILED';report['error']=str(exc);report['traceback']=traceback.format_exc();traceback.print_exc()
    finally:
        with open(DBG/'G1_DLJP_YPS.json','w',encoding='utf-8') as f:json.dump(report,f,indent=2,ensure_ascii=False)
        if report['scenarios']:
            with open(DBG/'G1_DLJP_YPS.csv','w',newline='',encoding='utf-8-sig') as f:
                w=csv.DictWriter(f,fieldnames=list(report['scenarios'][0]));w.writeheader();w.writerows(report['scenarios'])
    return 0 if report['status'].startswith('SUCCESS') else 1

if __name__=='__main__':raise SystemExit(main())

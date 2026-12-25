"""01_reach_table.py -- master reach table for the Turkiye river routing model.
Inputs : reaches_tr_bbox.npz (+ hydrorivers_tr_bbox_attrs.csv, same order, for DIST_DN_KM/ENDORHEIC/HYBAS_L12),
         GADM level-0, HydroBASINS lev06 standard polygons, lake-edition lev06/lev12 dbf (extracted from zip),
         GEBCO 2026 nc, MERRA-2 runoff climatology grid, ERA5 daily tp grid.
Outputs: cache/reach_table.npz, tables/reach_table.csv (54,283 rows, same order as reaches_tr_bbox.npz)."""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))).replace("\\", "/")
_P1 = (_os.environ.get("P1_ROOT") or _P2 + "/external/paper1").replace("\\", "/")
_DAO = (_os.environ.get("DAO_ROOT") or _P2 + "/external/surge_archive").replace("\\", "/")
_UC = (_os.environ.get("UC_ROOT") or _P2 + "/external/catalogue").replace("\\", "/")
_ADANA = (_os.environ.get("ADANA_ROOT") or _P2 + "/external/hydrobasins_src").replace("\\", "/")
_M2L = (_os.environ.get("M2L_ROOT") or _P2 + "/external/merra2_land").replace("\\", "/")
_DL = (_os.environ.get("DOWNLOAD_DIR") or _P2 + "/external/downloads").replace("\\", "/")
import numpy as np, csv, os, zipfile, time, json, shapefile, netCDF4
from matplotlib.path import Path
from scipy.spatial import cKDTree
B=_P1
LOG=open(B+"/logs/01_reach_table.log","w")
def log(*a):
    s=" ".join(str(x) for x in a); print(s); LOG.write(s+"\n"); LOG.flush()
t0=time.time(); KN={}
W,E,S,N=25.0,45.5,35.5,42.5
# ------------------------------------------------------------------ 0. base arrays (read each key once)
d=np.load(B+"/reaches_tr_bbox.npz")
hy=d["hyriv"].astype(np.int64); nxt=d["next_down"].astype(np.int64); catch=d["catch"].astype(np.float64)
up=d["upland"].astype(np.float64); dis=d["dis"].astype(np.float64); ordst=d["ord"].astype(np.int32)
mainr=d["main_riv"].astype(np.int64); L=d["length"].astype(np.float64)
x0=d["x0"].astype(np.float64); y0=d["y0"].astype(np.float64); x1=d["x1"].astype(np.float64); y1=d["y1"].astype(np.float64)
n=len(hy); log("reaches",n)
with open(B+"/hydrorivers_tr_bbox_attrs.csv") as f:
    r=csv.reader(f); hdr=next(r); rows=list(r)
ix={k:i for i,k in enumerate(hdr)}
assert np.array_equal(np.array([int(x[0]) for x in rows]),hy), "csv order differs from npz"
dist_dn=np.array([float(x[ix["DIST_DN_KM"]]) for x in rows]); dist_up=np.array([float(x[ix["DIST_UP_KM"]]) for x in rows])
endo=np.array([int(x[ix["ENDORHEIC"]]) for x in rows],dtype=np.int8)
l12=np.array([int(x[ix["HYBAS_L12"]]) for x in rows],dtype=np.int64)
ord_clas=np.array([int(x[ix["ORD_CLAS"]]) for x in rows],dtype=np.int32); ord_flow=np.array([int(x[ix["ORD_FLOW"]]) for x in rows],dtype=np.int32)
del rows
# ------------------------------------------------------------------ 1. topology
pos={int(h):i for i,h in enumerate(hy)}
idx_down=np.array([pos.get(int(v),-1) for v in nxt],dtype=np.int64)
has=idx_down>=0
is_outlet=(~has).astype(np.int8)
n_children=np.bincount(idx_down[has],minlength=n).astype(np.int32)
log("with parent",int(has.sum()),"outlets",int(is_outlet.sum()),"(NEXT_DOWN==0:",int((nxt==0).sum()),", outside box:",int(((nxt!=0)&~has).sum()),")")
# topological order: try upland ascending, verify, else DFS post-order
order=np.argsort(up,kind="stable")
rank=np.empty(n,dtype=np.int64); rank[order]=np.arange(n)
bad_edges=int((rank[idx_down[has]]<=rank[has]).sum())
viol_up=int((up[idx_down[has]]<=up[has]).sum())
if bad_edges==0:
    topo_note="upland-ascending sort is a valid topological order (0 of %d edges violated, %d parent<=child upland)"%(int(has.sum()),viol_up)
else:
    # iterative DFS post-order from each outlet (children before parent)
    ch=[[] for _ in range(n)]
    for i in np.where(has)[0]: ch[idx_down[i]].append(i)
    out=[]; seen=np.zeros(n,bool)
    for root in np.where(~has)[0]:
        stack=[(root,0)]
        while stack:
            node,k=stack[-1]
            if k<len(ch[node]): stack[-1]=(node,k+1); stack.append((ch[node][k],0))
            else: stack.pop(); out.append(node); seen[node]=True
    order=np.array(out,dtype=np.int64); rank[order]=np.arange(n)
    assert seen.all() and (rank[idx_down[has]]>rank[has]).all()
    topo_note="upland sort violated on %d edges -> DFS post-order used (verified)"%bad_edges
log("topology:",topo_note); KN["topo_check"]=topo_note
topo_order=order.astype(np.int64)
# accumulated own catchment inside the box, complete flag
catch_acc=catch.copy()
for i in topo_order:
    j=idx_down[i]
    if j>=0: catch_acc[j]+=catch_acc[i]
complete=(catch_acc>=0.97*up).astype(np.int8)
log("complete (>=97%% of UPLAND inside box): %d (%.1f%%)"%(complete.sum(),100*complete.mean()))
# path length to outlet: in-box sum of downstream LENGTH_KM vs DIST_DN_KM
path_box=np.zeros(n); root=np.arange(n)
for i in topo_order[::-1]:
    j=idx_down[i]
    if j>=0: path_box[i]=path_box[j]+L[j]; root[i]=root[j]
chain_true=(nxt[root]==0)
dd=np.abs(path_box-dist_dn)[chain_true]
log("DIST_DN_KM vs in-box path sum (chains ending at NEXT_DOWN==0, n=%d): median %.2f p99 %.2f max %.2f km"%(chain_true.sum(),*np.percentile(dd,[50,99,100])))
distdn_ok=np.percentile(dd,99)<5.0
path_len_km=dist_dn.copy() if distdn_ok else path_box.copy()
log("path_len_km taken from","DIST_DN_KM (consistent)" if distdn_ok else "in-box sum (DIST_DN inconsistent)")
KN["dist_dn_consistent"]=bool(distdn_ok); KN["dist_dn_vs_path_median_km"]=round(float(np.median(dd)),3)
# ------------------------------------------------------------------ 2. line direction
tol=0.002
px0=x0[idx_down[has]]; py0=y0[idx_down[has]]; px1=x1[idx_down[has]]; py1=y1[idx_down[has]]
d_lf=np.hypot(x1[has]-px0,y1[has]-py0); d_ll=np.hypot(x1[has]-px1,y1[has]-py1)
d_ff=np.hypot(x0[has]-px0,y0[has]-py0); d_fl=np.hypot(x0[has]-px1,y0[has]-py1)
last_touch=np.minimum(d_lf,d_ll)<tol; first_touch=np.minimum(d_ff,d_fl)<tol
share_last=float(last_touch.mean()); share_first=float(first_touch.mean())
log("line direction: child LAST vertex touches parent %.4f (parent first %.4f, parent last %.4f); child FIRST vertex touches parent %.4f"%(share_last,float((d_lf<tol).mean()),float((d_ll<tol).mean()),share_first))
KN["direction_match_share"]=round(share_last,5)
# downstream endpoint: last vertex by default; reversed if only the first vertex touches the parent
dir_ok=np.ones(n,dtype=np.int8); rev=np.zeros(n,bool)
hi=np.where(has)[0]; rev[hi[(~last_touch)&first_touch]]=True; dir_ok[hi[~last_touch]]=0
x_dn=np.where(rev,x0,x1); y_dn=np.where(rev,y0,y1); x_upn=np.where(rev,x1,x0); y_upn=np.where(rev,y1,y0)
xm=0.5*(x0+x1); ym=0.5*(y0+y1)
log("reversed lines:",int(rev.sum()),"unmatched (dir_ok=0):",int((dir_ok==0).sum()))
# ------------------------------------------------------------------ 3. in_tr from GADM level-0
gpath=_UC + "/data/gadm/gadm41_TUR_0.shp"
if not os.path.exists(gpath):
    gd=B+"/data/gadm"; os.makedirs(gd,exist_ok=True)
    zipfile.ZipFile(_M2L + "/gadm41_TUR_shp.zip").extractall(gd); gpath=gd+"/gadm41_TUR_0.shp"
g=shapefile.Reader(gpath); in_tr=np.zeros(n,bool); P=np.c_[xm,ym]
for sh in g.iterShapes():
    parts=list(sh.parts)+[len(sh.points)]; pts=np.asarray(sh.points)
    for a,b in zip(parts[:-1],parts[1:]):
        ring=pts[a:b]; bx=ring.min(0); bxx=ring.max(0)
        cand=np.where((~in_tr)&(xm>=bx[0])&(xm<=bxx[0])&(ym>=bx[1])&(ym<=bxx[1]))[0]
        if len(cand)==0: continue
        in_tr[cand]|=Path(ring).contains_points(P[cand])
in_tr=in_tr.astype(np.int8)
log("in_tr reaches:",int(in_tr.sum()),"(%.1f s)"%(time.time()-t0)); KN["reaches_in_tr"]=int(in_tr.sum())
# ------------------------------------------------------------------ 4. hybas6 via point-in-polygon (standard edition lev06)
h=shapefile.Reader(_ADANA + "/data/hydrobasins/hybas_eu_lev06_v1c.shp")
hf=[f[0] for f in h.fields[1:]]; hi_id=hf.index("HYBAS_ID"); hi_pf=hf.index("PFAF_ID"); hi_sa=hf.index("SUB_AREA"); hi_ua=hf.index("UP_AREA")
polys=[]; std6_pfaf2id={}; std6_id2pfaf={}
for sr in h.iterShapeRecords():
    rec=sr.record; std6_pfaf2id[int(rec[hi_pf])]=int(rec[hi_id]); std6_id2pfaf[int(rec[hi_id])]=int(rec[hi_pf])
    bx=sr.shape.bbox
    if bx[2]<W or bx[0]>E or bx[3]<S or bx[1]>N: continue
    polys.append((float(rec[hi_sa]),int(rec[hi_id]),int(rec[hi_pf]),float(rec[hi_ua]),sr.shape))
polys.sort(key=lambda p:-p[0])          # largest first; smaller (nested) polygons overwrite -> holes ignored safely
hybas6=np.zeros(n,dtype=np.int64); pfaf6=np.zeros(n,dtype=np.int64); hy6_area=np.zeros(n); hy6_uparea=np.zeros(n)
for sa,hid,pf,ua,sh in polys:
    parts=list(sh.parts)+[len(sh.points)]; pts=np.asarray(sh.points)
    for a,b in zip(parts[:-1],parts[1:]):
        ring=pts[a:b]; bx=ring.min(0); bxx=ring.max(0)
        cand=np.where((xm>=bx[0])&(xm<=bxx[0])&(ym>=bx[1])&(ym<=bxx[1]))[0]
        if len(cand)==0: continue
        m=Path(ring).contains_points(P[cand]); sel=cand[m]
        hybas6[sel]=hid; pfaf6[sel]=pf; hy6_area[sel]=sa; hy6_uparea[sel]=ua
assigned=hybas6>0
log("hybas6 assigned: %d (%.2f%%), distinct basins %d, lev06 polygons tested %d (%.1f s)"%(assigned.sum(),100*assigned.mean(),len(np.unique(hybas6[assigned])),len(polys),time.time()-t0))
KN["hybas6_assigned_share"]=round(float(assigned.mean()),5); KN["hybas6_distinct"]=int(len(np.unique(hybas6[assigned])))
# nearest-polygon fallback for the few unassigned midpoints (coastal sliver / box edge): use nearest assigned reach midpoint
if (~assigned).any():
    tr=cKDTree(P[assigned]); _,ii=tr.query(P[~assigned]); src=np.where(assigned)[0][ii]
    hybas6_fill=hybas6.copy(); hybas6_fill[~assigned]=hybas6[src]; pfaf6_fill=pfaf6.copy(); pfaf6_fill[~assigned]=pfaf6[src]
else: hybas6_fill=hybas6.copy(); pfaf6_fill=pfaf6.copy()
# ------------------------------------------------------------------ 4b. cross-check with HYBAS_L12 via lake-edition level-12 table
lake=B+"/data/hydrobasins_lake"; os.makedirs(lake,exist_ok=True)
members=["hybas_lake_eu_lev06_v1c.dbf","hybas_lake_eu_lev06_v1c.prj","hybas_lake_eu_lev12_v1c.dbf","hybas_lake_eu_lev12_v1c.prj"]
if not all(os.path.exists(lake+"/"+m) for m in members):
    z=zipfile.ZipFile(_DL + "/hybas_lake_eu_lev01-12_v1c.zip")
    for m in members:
        if not os.path.exists(lake+"/"+m): z.extract(m,lake)
    z.close()
r12=shapefile.Reader(dbf=open(lake+"/hybas_lake_eu_lev12_v1c.dbf","rb")); f12=[f[0] for f in r12.fields[1:]]
j_id=f12.index("HYBAS_ID"); j_pf=f12.index("PFAF_ID")
lake12_exact=set(); lake12_base={}
for rec in r12.iterRecords():
    i=int(rec[j_id]); lake12_exact.add(i); lake12_base.setdefault(i//10,int(rec[j_pf]))
exact=np.array([int(v) in lake12_exact for v in l12]); base=np.array([int(v)//10 in lake12_base for v in l12])
log("HYBAS_L12 in lake lev12 table: exact id %.4f, ignoring last digit %.4f (ids ending 1/2 = lake sides)"%(exact.mean(),base.mean()))
KN["hybas_l12_in_lake_table_share"]=round(float(base.mean()),5)
pfaf12=np.array([lake12_base.get(int(v)//10,0) for v in l12],dtype=np.int64)
pfaf6_l12=pfaf12//10**6
hybas6_pfaf=np.array([std6_pfaf2id.get(int(p),0) for p in pfaf6_l12],dtype=np.int64)
both=(pfaf6_l12>0)&assigned
agree_pf=float((pfaf6_l12[both]==pfaf6[both]).mean()); agree_id=float((hybas6_pfaf[both]==hybas6[both]).mean())
log("PFAF route: pfaf6 from HYBAS_L12 available for %.4f; agreement with point-in-polygon pfaf6 %.4f, hybas6 %.4f (n=%d)"%(float((pfaf6_l12>0).mean()),agree_pf,agree_id,both.sum()))
KN["pfaf6_vs_pip_agreement"]=round(agree_pf,5)
# lake-edition lev06 pfaf codes vs standard lev06 pfaf codes (set overlap in the box)
r6=shapefile.Reader(dbf=open(lake+"/hybas_lake_eu_lev06_v1c.dbf","rb")); f6=[f[0] for f in r6.fields[1:]]
k_pf=f6.index("PFAF_ID"); lake6_pf=set(int(rec[k_pf]) for rec in r6.iterRecords())
used=set(int(p) for p in np.unique(pfaf6[assigned]))
log("standard lev06 pfaf codes used in box: %d, of which present in lake lev06 table: %d"%(len(used),len(used&lake6_pf)))
# disagreement diagnostics
dis_m=both&(pfaf6_l12!=pfaf6)
if dis_m.any():
    # how many disagreeing reaches are near a lev06 boundary is unknown; report share where the L12-derived basin is a neighbour (same first 4 digits)
    same4=(pfaf6_l12[dis_m]//100==pfaf6[dis_m]//100)
    log("  disagreements: %d; same level-4 parent %.3f; in_tr share %.3f; upland median %.1f km2"%(dis_m.sum(),same4.mean(),in_tr[dis_m].mean(),np.median(up[dis_m])))
# ------------------------------------------------------------------ 5. elevation (GEBCO nearest cell), slope
nc=netCDF4.Dataset(_DAO + "/gebco/gebco_2026_n47.386_s34.0_w23.37_e45.482.nc")
glat=nc["lat"][:].astype(np.float64); glon=nc["lon"][:].astype(np.float64); elev=nc["elevation"][:]; nc.close()
elev=np.asarray(elev.filled(-32768) if np.ma.isMaskedArray(elev) else elev).astype(np.int16)
dlat=(glat[-1]-glat[0])/(len(glat)-1); dlon=(glon[-1]-glon[0])/(len(glon)-1)
def zat(x,y):
    i=np.clip(np.rint((y-glat[0])/dlat).astype(int),0,len(glat)-1); j=np.clip(np.rint((x-glon[0])/dlon).astype(int),0,len(glon)-1)
    return elev[i,j].astype(np.float32)
z_up=zat(x_upn,y_upn); z_down=zat(x_dn,y_dn); z_mid=zat(xm,ym); del elev
drop=z_up-z_down; pos_drop=drop>0
slope=(np.maximum(drop,0.5)/np.maximum(L*1000.0,1.0)).astype(np.float32)
log("elevation: z_up median %.0f m, z_down median %.0f m; positive drop share %.4f; slope median %.5f"%(np.median(z_up),np.median(z_down),pos_drop.mean(),np.median(slope)))
KN["slope_from_positive_drop_share"]=round(float(pos_drop.mean()),5)
# ------------------------------------------------------------------ 6. forcing grid indices
m2=np.load(B+"/merra2_runoff_clim.npz"); mlat=m2["lat"]; mlon=m2["lon"]; clim=m2["clim"]
assert clim.shape==(31,34) and abs(mlat[0]-33.5)<1e-6 and abs(mlon[0]-24.375)<1e-6
MI,MJ=np.meshgrid(np.arange(len(mlat)),np.arange(len(mlon)),indexing="ij"); land=np.isfinite(clim)
cosl=np.cos(np.deg2rad(39.0))
tree=cKDTree(np.c_[mlon[MJ[land]]*cosl,mlat[MI[land]]]); _,ii=tree.query(np.c_[xm*cosl,ym])
m2_i=(MI[land][ii]*len(mlon)+MJ[land][ii]).astype(np.int32)
m2_dist_deg=np.hypot((mlon[MJ[land][ii]]-xm)*cosl,mlat[MI[land][ii]]-ym).astype(np.float32)
e5=np.load(_UC + "/cache/era5_tp/era5_tp_daily_2010.npz"); elat=e5["lat"]; elon=e5["lon"]
assert len(elat)==56 and len(elon)==89
ela=np.clip(np.rint((ym-elat[0])/(elat[1]-elat[0])).astype(int),0,55); elo=np.clip(np.rint((xm-elon[0])/(elon[1]-elon[0])).astype(int),0,88)
e5_i=(ela*89+elo).astype(np.int32)
log("m2_i: %d distinct land cells used, max distance to land cell %.2f deg-equiv; e5_i: %d distinct cells"%(len(np.unique(m2_i)),m2_dist_deg.max(),len(np.unique(e5_i))))
# ------------------------------------------------------------------ 7. basin names per MAIN_RIV
names={20791150:"Firat-Dicle",20576932:"Kizilirmak",20589050:"Sakarya",20583911:"Yesilirmak",20629151:"Aras",20578041:"Coruh",
 20605822:"Susurluk",20666197:"Buyuk Menderes",20684612:"Ceyhan",20681925:"Seyhan",20644244:"Gediz",20579031:"Filyos",20688755:"Goksu",
 20597827:"Meric",20692476:"Asi",20682231:"Dalaman",20679511:"Aksu Antalya",
 # named from outlet coordinates (upland >= 2000 km2)
 20662900:"Urmiye Golu",20662710:"Urmiye Golu",20662899:"Urmiye Golu",              # sinks at 45.37E 37.71N (Lake Urmia, Iran)
 20663412:"Konya Kapali-Carsamba",20666303:"Konya Kapali-Eregli",20666304:"Konya Kapali-Eregli",
 20565620:"Rioni",20561290:"Enguri",                                               # Georgia
 20696363:"Kuveyk-Halep Kapali",20692362:"Cebbul Golu",20692285:"Cebbul Golu",     # Syria, Aleppo closed basins
 20641991:"Tuz Golu",20641990:"Tuz Golu",20641880:"Tuz Golu",
 20643352:"Van Golu",20644038:"Van Golu",20644441:"Van Golu",20643350:"Van Golu",
 20645889:"Aksehir-Eber Golu",20645977:"Aksehir-Eber Golu",
 20704105:"Radd-Cezire",                                                           # leaves box at 41.17E 35.44N (Syrian Jazira)
 20657259:"Kucuk Menderes",20637223:"Bakircay",20592049:"Harsit",20679574:"Bogacay",20688801:"Esen",20679972:"Koprucay",
 20560290:"Mandra-Burgas",20590047:"Buyuk Melen",20662014:"Burdur Golu",20606276:"Biga",20573043:"Devrekani",20576403:"Bartin",
 20607896:"Gonen",20681412:"Berdan",20594078:"Melet",
 # 1000-2000 km2 systems that could be identified with confidence
 20614993:"Karamenderes",20649720:"Develi Kapali",20649636:"Develi Kapali",20604859:"Iznik-Karsak",20681399:"Manavgat",
 20684826:"Lamas",20564051:"Khobi",20592628:"Bolaman",20588071:"Firtina",20671799:"Saricay",20569047:"Supsa",20680532:"Koycegiz",
 20684384:"Elmali Kapali",20568433:"Veleka",20700341:"Nahr al-Kabir",20592538:"Iyidere",20593868:"Degirmendere",20689577:"Demre",
 20660000:"Acigol"}
basin_name=np.array([names.get(int(m),"") for m in mainr],dtype="U24")
# check: every named system exists and upland of unnamed systems >= 2000?
sysmax={}
for mr in np.unique(mainr):
    sel=np.where(mainr==mr)[0]; sysmax[int(mr)]=float(up[sel].max())
missing=[k for k in names if k not in sysmax]; unnamed_big=[(k,v) for k,v in sysmax.items() if v>=2000 and k not in names]
log("named systems %d (missing ids %s); unnamed systems with upland>=2000: %s"%(len(names),missing,unnamed_big))
log("reaches with a basin name: %d (%.1f%%)"%((basin_name!="").sum(),100*(basin_name!="").mean()))
# ------------------------------------------------------------------ 8. summary numbers
o_tr=(is_outlet==1)&(in_tr==1)
KN["outlets_in_tr_upland_ge500"]=int((o_tr&(up>=500)).sum()); KN["outlets_in_tr_upland_ge100"]=int((o_tr&(up>=100)).sum())
KN["outlets_total"]=int(is_outlet.sum()); KN["complete_share"]=round(float(complete.mean()),4)
KN["reaches_in_tr_upland_ge100"]=int(((in_tr==1)&(up>=100)).sum())
log("outlets in TR: upland>=500: %d, >=100: %d"%(KN["outlets_in_tr_upland_ge500"],KN["outlets_in_tr_upland_ge100"]))
# ------------------------------------------------------------------ 9. write outputs
cols=[("hyriv",hy),("next_down",nxt),("main_riv",mainr),("catch",catch),("upland",up),("dis",dis),("ord",ordst),("ord_clas",ord_clas),("ord_flow",ord_flow),
 ("length",L),("x0",x0),("y0",y0),("x1",x1),("y1",y1),
 ("idx_down",idx_down),("n_children",n_children),("topo_rank",rank),("is_outlet",is_outlet),("endorheic",endo),
 ("path_len_km",path_len_km),("path_len_box_km",path_box),("dist_up_km",dist_up),("catch_acc_km2",catch_acc),("complete",complete),
 ("dir_ok",dir_ok),("x_up",x_upn),("y_up",y_upn),("x_dn",x_dn),("y_dn",y_dn),("xm",xm),("ym",ym),
 ("in_tr",in_tr),("hybas_l12",l12),("hybas6",hybas6_fill),("pfaf6",pfaf6_fill),("hybas6_pip",hybas6),("hybas6_pfaf",hybas6_pfaf),("pfaf6_l12",pfaf6_l12),
 ("hybas6_area_km2",hy6_area),("hybas6_uparea_km2",hy6_uparea),
 ("z_up",z_up),("z_down",z_down),("z_mid",z_mid),("slope",slope),("m2_i",m2_i),("m2_dist_deg",m2_dist_deg),("e5_i",e5_i),("basin_name",basin_name)]
out={k:v for k,v in cols}; out["topo_order"]=topo_order
out["meta"]=np.array(json.dumps({"topo_note":topo_note,"direction":"last vertex (x1,y1) is downstream; child last vertex = parent first vertex",
 "path_len_km":"DIST_DN_KM (shapefile) -- distance from reach downstream end to final sink" if distdn_ok else "in-box sum of downstream LENGTH_KM",
 "m2_grid":"lat 33.5+0.5*i (31), lon 24.375+0.625*j (34), m2_i=i*34+j, nearest finite-clim (land) cell",
 "e5_grid":"lat 47.75-0.25*i (56), lon 23.5+0.25*j (89), e5_i=i*89+j","slope":"max(z_up-z_down,0.5 m)/(length km*1000)",
 "hybas6":"standard-edition lev06 point-in-polygon at midpoint (nearest neighbour fill where unassigned); hybas6_pip raw; hybas6_pfaf from HYBAS_L12 via lake-edition pfaf"}))
np.savez_compressed(B+"/cache/reach_table.npz",**out)
with open(B+"/tables/reach_table.csv","w",newline="") as f:
    w=csv.writer(f); w.writerow([k for k,_ in cols]+["topo_order"])
    def mkfmt(k,v):
        if v.dtype.kind in "iu": return lambda x:str(int(x))
        if v.dtype.kind=="f":
            if k=="slope": return lambda x:"%.6g"%x
            return lambda x:("%.5f"%x) if abs(x)<1e4 else ("%.2f"%x)
        return lambda x:str(x)
    fmt=[mkfmt(k,v) for k,v in cols]
    arrs=[v for _,v in cols]
    for i in range(n):
        w.writerow([fmt[c](arrs[c][i]) for c in range(len(cols))]+[str(int(topo_order[i]))])
log("wrote cache/reach_table.npz and tables/reach_table.csv, columns:",len(cols)+1,"rows:",n)
log("KEY_NUMBERS "+json.dumps(KN))
log("done %.1f s"%(time.time()-t0)); LOG.close()

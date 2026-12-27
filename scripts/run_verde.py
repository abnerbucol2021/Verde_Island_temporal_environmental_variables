"""Verde Island 80-km extraction; adapted from Abner Bucol's public Scripts 1–20.
All output goes into --out. Source 01_raw is read only. No inferred historical coral or fishing effort.
"""
from pathlib import Path
import argparse, hashlib, json, math, re, sys, traceback, time
from concurrent.futures import ThreadPoolExecutor
from threading import Lock
import numpy as np
import pandas as pd
import xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import ndimage, stats
from scipy.spatial import cKDTree
from shapely.geometry import Point, box, mapping
from shapely.ops import transform as shp_transform
from pyproj import Transformer
import geopandas as gpd
import rasterio
from rasterio.merge import merge
from rasterio.features import rasterize
from rasterio.transform import from_origin
import requests

LAT,LON,RADIUS,SITE=13.57224,121.08587,80,"Verde Island"
YEARS=np.arange(1900,2019)
COMMIT="ed43b77aabd78bbef275a6b95fce251abd33e4b4"
def distance(lat,lon,yy,xx):
    a=np.sin(np.radians(yy-lat)/2)**2+np.cos(np.radians(lat))*np.cos(np.radians(yy))*np.sin(np.radians(xx-lon)/2)**2
    return 6371.0088*2*np.arcsin(np.sqrt(np.clip(a,0,1)))
def project(lat,lon,r):
    epsg=32600+int((lon+180)//6)+1
    f=Transformer.from_crs(4326,epsg,always_xy=True).transform
    b=Transformer.from_crs(epsg,4326,always_xy=True).transform
    x,y=f(lon,lat)
    return epsg,f,b,Point(x,y).buffer(r*1000)
def one(folder,pattern):
    matches=sorted(folder.rglob(pattern))
    if len(matches)!=1: raise RuntimeError(f"Expected exactly one {pattern} in {folder}; got {len(matches)}. Check original clean input folders.")
    return matches[0]
def digest(p):
    h=hashlib.sha256()
    with open(p,"rb") as f:
        for data in iter(lambda:f.read(1024*1024),b""): h.update(data)
    return h.hexdigest()
def pair(folder,prefix):
    paths=[one(folder,f"{prefix}*{a}_{b}*.nc") for a,b in [(1850,1900),(1901,2021)]]
    pieces=[]
    for p in paths:
        with xr.open_dataset(p,decode_times=False) as ds:
            m=re.search(r"years?\s+since\s+(\d{4})",ds.time.attrs.get("units",""),re.I)
            if not m: raise ValueError(f"Unexpected time encoding: {p}")
            v=ds.time.values
            if not np.allclose(v,np.rint(v),rtol=0,atol=1e-6): raise ValueError(f"Non-integer calendar offsets: {p}")
            y=int(m.group(1))+np.rint(v).astype(int)
            keep=np.flatnonzero(np.isin(y,YEARS))
            d=ds.isel(time=keep).assign_coords(time=y[keep]).rename(time="year").load()
            pieces.append(d)
    d=xr.concat(pieces,dim="year",join="exact").sortby("year")
    if not np.array_equal(d.year.values,YEARS): raise ValueError(f"Missing or duplicate annual records in {prefix}")
    return d,paths

def coverage(lats,lons,lat,lon,r):
    _,f,b,poly=project(lat,lon,r)
    w,s,e,n=shp_transform(b,poly).bounds
    dy=np.median(np.abs(np.diff(lats))); dx=np.median(np.abs(np.diff(lons)))
    if w<min(lons)-dx/2 or e>max(lons)+dx/2 or s<min(lats)-dy/2 or n>max(lats)+dy/2: raise ValueError("Source grid does not cover full requested buffer")
    return f,poly,dx,dy

def historical(raw,lat,lon,r):
    p=one(raw/"ERSST","ersstv5_philippines_1900_2018.nc")
    with xr.open_dataset(p) as ds:
        s=ds.sst.sel(time=slice("1900-01-01","2018-12-31")).load()
    xx,yy=np.meshgrid(s.lon.values,s.lat.values)
    dist=distance(lat,lon,yy,xx)
    vals=s.transpose("time","lat","lon").values
    valid=np.isfinite(vals).all(axis=0)
    if not valid.any(): raise RuntimeError("No complete valid ERSST cell")
    i,j=np.unravel_index(np.argmin(np.where(valid,dist,np.inf)),dist.shape)
    monthly=pd.DataFrame({"time":pd.to_datetime(s.time.values),"sst_degC":vals[:,i,j]})
    monthly["year"]=monthly.time.dt.year; monthly["month"]=monthly.time.dt.month
    if len(monthly)!=1428 or monthly.duplicated(["year","month"]).any() or not (monthly.groupby("year").size()==12).all(): raise ValueError("SST monthly coverage failed")
    monthly["grid_latitude"]=float(yy[i,j]); monthly["grid_longitude"]=float(xx[i,j]); monthly["grid_center_distance_km"]=float(dist[i,j])
    monthly["requested_buffer_km"]=r; monthly["buffer_applied"]=False
    a=monthly.groupby("year").sst_degC.agg(sst_degC="mean",sst_sd_monthly_degC="std",sst_min_monthly_degC="min",sst_max_monthly_degC="max")
    # Supplementary footprint sensitivity: overlap of 80 km buffer and valid
    # coarse ERSST footprints. This is not higher-resolution local SST.
    f,poly,dx,dy=coverage(s.lat.values,s.lon.values,lat,lon,r)
    sw=np.zeros(valid.shape)
    for ii,jj in zip(*np.where(valid)):
        cx,cy=xx[ii,jj],yy[ii,jj]
        sw[ii,jj]=shp_transform(f,box(cx-dx/2,cy-dy/2,cx+dx/2,cy+dy/2)).intersection(poly).area
    if sw.sum()<=0: raise RuntimeError("No valid ERSST source footprints overlap radius")
    monthly["sst_footprint_weighted_degC"]=np.average(vals[:,sw>0],axis=1,weights=sw[sw>0])
    monthly["sst_footprint_overlap_cells"]=int((sw>0).sum())
    monthly["sst_footprint_buffer_fraction"]=sw.sum()/poly.area
    a["sst_footprint_weighted_degC"]=monthly.groupby("year").sst_footprint_weighted_degC.mean()

    pop,pp=pair(raw/"HYDE_population"/"ISIMIP3a_histsoc_5arcmin_clean","population_histsoc_5arcmin_annual_")
    v=pop["total-population"].transpose("year","lat","lon")
    coverage(v.lat.values,v.lon.values,lat,lon,r)
    x,y=np.meshgrid(v.lon.values,v.lat.values); d=distance(lat,lon,y,x)
    sel=v.values.astype(float)[:,d<=r]; n=np.isfinite(sel).sum(axis=1)
    if not np.all(n>0) or np.nanmin(sel)<0: raise ValueError("Invalid population data")
    poptab=pd.DataFrame({"year":YEARS,"population_sum":np.nansum(sel,axis=1),"n_grid_cells":sel.shape[1],"n_nonmissing_cells":n,"buffer_km":r}).set_index("year")
    tot,lp=pair(raw/"LUH2_landuse","landuse-totals_histsoc_annual_")
    urb,up=pair(raw/"LUH2_landuse","landuse-urbanareas_histsoc_annual_")
    ll=tot.lat.values; oo=tot.lon.values
    if not np.array_equal(ll,urb.lat.values) or not np.array_equal(oo,urb.lon.values): raise ValueError("Land use grid mismatch")
    f,poly,dx,dy=coverage(ll,oo,lat,lon,r)
    weights=np.zeros((len(ll),len(oo)))
    for i,y in enumerate(ll):
        for j,x in enumerate(oo):
            cell=box(x-dx/2,y-dy/2,x+dx/2,y+dy/2)
            weights[i,j]=shp_transform(f,cell).intersection(poly).area/1e6
    buf_area=poly.area/1e6
    if not np.isclose(weights.sum(),buf_area,rtol=1e-4): raise ValueError("Land grid does not cover buffer")
    w=weights>0
    wt=pd.DataFrame([{"latitude":ll[i],"longitude":oo[j],"overlap_km2":weights[i,j]} for i,j in zip(*np.where(w))])
    land=pd.DataFrame(index=YEARS); land.index.name="year"
    keys={"cropland_total":"cropland","cropland_rainfed":"cropland_rainfed","cropland_irrigated":"cropland_irrigated","pastures":"pasture","forests_and_natural_vegetation":"forest_natural","urbanareas":"urban"}
    for source,label in keys.items():
        z=(urb if source=="urbanareas" else tot)[source].transpose("year","lat","lon").values[:,w]
        if np.nanmin(z)<-1e-8 or np.nanmax(z)>1+1e-8 or not np.isfinite(z).any(axis=1).all(): raise ValueError(f"Invalid fractions {source}")
        area=np.nansum(z*weights[w],axis=1)
        land[label+"_area_km2"]=area
        land[label+"_percent_of_buffer"]=100*area/buf_area
        land[label+"_valid_overlap_km2"]=np.sum(np.isfinite(z)*weights[w],axis=1)
    land["agricultural_area_km2"]=land.cropland_area_km2+land.pasture_area_km2
    land["agricultural_percent_of_buffer"]=land.cropland_percent_of_buffer+land.pasture_percent_of_buffer
    master=pd.DataFrame(index=YEARS);master.index.name="year"
    master["sst_degC"]=a.sst_degC;master[f"population_{r}km"]=poptab.population_sum
    for label in ["cropland","pasture","forest_natural","urban","agricultural"]: master[f"{label}_percent_{r}km"]=land[label+"_percent_of_buffer"]
    if len(master)!=119 or master.isna().any().any(): raise ValueError("Master incomplete")
    return master,monthly,a,poptab,land,wt,[p]+pp+lp+up

def profile(m):
    rows=[]
    for col in m:
        a=m[col]; early=a.loc[1900:1919]; late=a.loc[1999:2018]
        e,l=early.mean(),late.mean()
        fit=stats.linregress(m.index,a)
        sen=stats.theilslopes(a,m.index)
        rows.append(dict(variable=col,early_mean=e,late_mean=l,change=l-e,change_percent=100*(l-e)/e if e!=0 else np.nan,change_1900_to_2018=a.iloc[-1]-a.iloc[0],linear_slope_per_decade=10*fit.slope,sen_slope_per_decade=10*sen.slope,baseline_sd=early.std(ddof=1)))
    return pd.DataFrame(rows)

def historical_outputs(out,raw):
    m,monthly,a,pop,land,w,paths=historical(raw,LAT,LON,RADIUS)
    ext=out/"03_extracted"; t=out/"04_tables"; figs=out/"05_figures"
    for name,df in [("ersstv5_monthly_1900_2018",monthly),("ersstv5_annual_1900_2018",a.reset_index()),("population_ISIMIP3a_5arcmin_annual_1900_2018",pop.reset_index()),("landuse_ISIMIP3a_buffers_1900_2018",land.reset_index()),("historical_environmental_pressure_master_1900_2018",m.reset_index())]:
        df=df.copy();df.insert(0,"site",SITE);df.to_csv(ext/(name+".csv"),index=False)
    w.to_csv(t/"landuse_grid_overlap_weights.csv",index=False)
    p=profile(m);p.insert(0,"site",SITE);p.to_csv(t/"historical_environmental_change_early_vs_late.csv",index=False)
    profile(a[["sst_degC","sst_footprint_weighted_degC"]]).to_csv(t/"sst_coarse_grid_sensitivity.csv",index=False)
    comp=p.copy();comp["comparison_change"]=comp.change;comp["comparison_unit"]="percentage points"
    comp.loc[comp.variable=="sst_degC","comparison_unit"]="degC"
    comp.loc[comp.variable=="population_80km","comparison_change"]=comp.loc[comp.variable=="population_80km","change_percent"]
    comp.loc[comp.variable=="population_80km","comparison_unit"]="percent"
    comp[["site","variable","early_mean","late_mean","comparison_change","comparison_unit","change"]].to_csv(t/"Verde_Island_1900s_vs_late_period.csv",index=False)
    z=(m-m.loc[1900:1919].mean())/m.loc[1900:1919].std(ddof=1).replace(0,np.nan)
    z.to_csv(ext/"historical_environmental_baseline_z_1900_2018.csv")
    labels=["SST (°C)","Total population (persons)","Cropland (% of buffer)","Pasture (% of buffer)","Forest / natural vegetation (% of buffer)","Urban (% of buffer)"]
    fig,axs=plt.subplots(3,2,figsize=(11,9),sharex=True,layout="constrained")
    for i,(ax,col,lab) in enumerate(zip(axs.flat,m.columns[:6],labels)):
        ax.plot(m.index,m[col],color="#216b82",lw=1.8)
        ax.axvspan(1900,1919,color="#abc3d0",alpha=.45);ax.axvspan(1999,2018,color="#e2b28d",alpha=.45)
        ax.set_ylabel(lab);ax.grid(alpha=.2)
        e,l=p.iloc[i][["early_mean","late_mean"]]; ax.set_title(f"{e/1e6:,.2f}M → {l/1e6:,.2f}M" if i==1 else f"{e:,.2f} → {l:,.2f}")
    fig.suptitle("Verde Island | Historical environmental proxies, 1900–2018\n80 km population/land use; nearest valid 2° ERSST cell\nBlue shading: 1900–1919; tan: 1999–2018")
    fig.savefig(figs/"Fig_historical_environmental_trajectories.png",dpi=300);fig.savefig(figs/"Fig_historical_environmental_trajectories.pdf");plt.close(fig)
    fig,axs=plt.subplots(2,3,figsize=(12,6),layout="constrained")
    for i,(ax,lab) in enumerate(zip(axs.flat,labels)):
        row=p.iloc[i]; val=row.change_percent if i==1 else row.change; unit="%" if i==1 else ("°C" if i==0 else "percentage points")
        ax.bar([0],[val],color="#c06d36" if val>=0 else "#287d85",width=.5);ax.axhline(0,color="black",lw=.8);ax.set_xticks([]);ax.set_title(lab);ax.set_ylabel(unit);ax.grid(axis="y",alpha=.2)
        ax.text(0,val,f"{val:+,.2f}",ha="center",va="bottom" if val>=0 else "top")
        ax.margins(y=.20)
    fig.suptitle("Verde Island | 1999–2018 mean vs 1900–1919 mean")
    fig.savefig(figs/"Fig_historical_environmental_change_profiles.png",dpi=300);fig.savefig(figs/"Fig_historical_environmental_change_profiles.pdf");plt.close(fig)
    fig,axs=plt.subplots(2,3,figsize=(12,7),layout="constrained")
    for i,(ax,lab) in enumerate(zip(axs.flat,labels)):
        row=p.iloc[i]; vals=np.array([row.early_mean,row.late_mean])
        if i==1: vals/=1e6;lab="Total population (millions)"
        ax.bar([0,1],vals,color=["#6b9eaf","#c87236"],width=.62)
        ax.set_xticks([0,1],["1900–1919","1999–2018"])
        ax.set_title(lab);ax.grid(axis="y",alpha=.2);ax.margins(y=.15)
        for j,v in enumerate(vals):ax.text(j,v,f"{v:.2f}",ha="center",va="bottom")
        # SST starts at zero here to make bar magnitudes honest; separate time-series shows small variations.
    fig.suptitle("Verde Island | Early and late period means\nPopulation and land use: 80 km; SST: regional 2° reconstruction")
    fig.savefig(figs/"Fig_early_vs_late_period_means.png",dpi=300);fig.savefig(figs/"Fig_early_vs_late_period_means.pdf");plt.close(fig)
    print(p.to_string(index=False))
    return paths,m,monthly

def bathymetry(raw,out):
    paths=sorted((raw/"ETOPO2022_bathymetry").glob("ETOPO_2022_v1_15s_*_surface.tif"))
    if not paths: raise FileNotFoundError("Missing ETOPO surface tiles")
    epsg,f,b,buffer=project(LAT,LON,RADIUS)
    w,s,e,n=shp_transform(b,buffer).bounds
    margin=.01; bounds=(w-margin,s-margin,e+margin,n+margin)
    srcs=[]
    try:
        for p in paths:
            src=rasterio.open(p)
            if src.crs.to_epsg() not in (4326,9518): src.close();raise ValueError("Unexpected ETOPO horizontal CRS")
            if src.bounds.right<w or src.bounds.left>e or src.bounds.top<s or src.bounds.bottom>n: src.close()
            else: srcs.append(src)
        if not srcs: raise ValueError("No ETOPO tile intersects buffer")
        used=[Path(src.name) for src in srcs]
        mosaic,tr=merge(srcs,bounds=bounds,masked=True)
        elev=mosaic[0].astype(float).filled(np.nan)
    finally:
        for src in srcs: src.close()
    h,w=elev.shape; xs=tr.c+(np.arange(w)+.5)*tr.a;ys=tr.f+(np.arange(h)+.5)*tr.e
    x,y=np.meshgrid(xs,ys); inside=distance(LAT,LON,y,x)<=RADIUS
    if not np.isfinite(elev[inside]).all(): raise ValueError("Missing ETOPO cells in buffer")
    marine=inside&(elev<0);dep=np.where(elev<0,-elev,np.nan)
    dx,dy=abs(tr.a),abs(tr.e)
    area=6371.0088**2*np.radians(dx)*abs(np.sin(np.radians(ys+dy/2))-np.sin(np.radians(ys-dy/2)))
    cell=np.broadcast_to(area[:,None],elev.shape)
    shallow=marine&(dep<=30); labels,npatch=ndimage.label(shallow,np.ones((3,3),dtype=int))
    counts=np.bincount(labels.ravel(),weights=cell.ravel())[1:]
    slope=np.degrees(np.arctan(np.hypot(np.gradient(dep,axis=0)/(110574*dy),np.gradient(dep,axis=1)/(111320*np.cos(np.radians(y))*dx))))
    ma=cell[marine].sum();sh=cell[shallow].sum()
    result=dict(site=SITE,latitude=LAT,longitude=LON,buffer_km=RADIUS,marine_area_km2=ma,
         shallow_area_0_10m_km2=cell[marine&(dep<=10)].sum(),shallow_area_10_20m_km2=cell[marine&(dep>10)&(dep<=20)].sum(),
         shallow_area_20_30m_km2=cell[marine&(dep>20)&(dep<=30)].sum(),shallow_area_0_30m_km2=sh,shallow_area_0_50m_km2=cell[marine&(dep<=50)].sum(),
         shallow_0_30m_fraction_of_marine_area=sh/ma,mean_marine_depth_m=np.nanmean(dep[marine]),median_marine_depth_m=np.nanmedian(dep[marine]),
         mean_slope_0_30m_deg=np.nanmean(slope[shallow]),shallow_patch_count_0_30m=npatch,largest_shallow_patch_km2=counts.max(),
         mean_shallow_patch_km2=counts.mean(),shallow_patch_density_per_100km2=npatch/sh*100,shallow_fragmentation_index=1-counts.max()/sh,
         temporal_status="modern_static_or_quasi_static",dataset="ETOPO 2022 v1 surface 15 arcsec",buffer_method="Haversine grid-cell center")
    pd.DataFrame([result]).to_csv(out/"04_tables"/"spawning_habitat_capacity_bathymetry_80km_summary.csv",index=False)
    fig,ax=plt.subplots(figsize=(8,7),layout="constrained")
    display=np.where(marine,np.minimum(dep,1000),np.nan)
    im=ax.pcolormesh(xs,ys,display,cmap="Blues",shading="nearest",vmin=0,vmax=1000)
    ax.contour(x,y,shallow.astype(int),levels=[.5],colors="#ef9d27",linewidths=.5)
    ring=shp_transform(b,buffer).exterior;ax.plot(*ring.xy,color="#323232",lw=1);ax.scatter(LON,LAT,color="red",s=20)
    ax.set_aspect(1/np.cos(np.radians(LAT)));ax.set(xlabel="Longitude (°E)",ylabel="Latitude (°N)",title="Verde Island | ETOPO 2022 bathymetry\nOrange outline: marine cells ≤30 m (static proxy)")
    fig.colorbar(im,ax=ax,label="Depth (m; display capped at 1000)")
    fig.savefig(out/"05_figures"/"Fig_bathymetry_80km.png",dpi=300);fig.savefig(out/"05_figures"/"Fig_bathymetry_80km.pdf");plt.close(fig)
    print(result)
    return used

def atlas(out,local=None,workers=3):
    epsg,f,b,buffer=project(LAT,LON,RADIUS)
    raw=out/"01_raw"/"Allen_Coral_Atlas_WFS";raw.mkdir(parents=True,exist_ok=True)
    merged=raw/"Verde_Island_Allen_Coral_Atlas_benthic_tiled.geojson"
    if local:
        g=gpd.read_file(local)
    elif merged.exists() and (out/"07_logs"/"atlas_tile_coverage.csv").exists():
        # Complete merged snapshot already produced after every required tile succeeded.
        g=gpd.read_file(merged)
    else:
        # Official academic WFS endpoint used in original Script 11b.
        # A failure is an error, not an empty habitat extent; tiles are cached only after successful validation.
        cache=raw/"tiles";cache.mkdir(exist_ok=True)
        west,south,east,north=shp_transform(b,buffer).bounds
        features={}
        lock=Lock(); records=[]
        def fetch(w,s,e,n,depth=0):
            bbox=f"{w:.7f},{s:.7f},{e:.7f},{n:.7f},EPSG:4326"
            target=cache/(hashlib.sha256(bbox.encode()).hexdigest()[:20]+".json")
            if target.exists(): data=json.loads(target.read_text(encoding="utf-8"))
            else:
                q=dict(service="WFS",version="2.0.0",request="GetFeature",typeNames="coral-atlas:benthic_data_verbose",outputFormat="application/json",srsName="EPSG:4326",bbox=bbox,count=5000)
                for attempt in range(3):
                    try:
                        response=requests.get("https://allencoralatlas.org/geoserver/ows",params=q,headers={"User-Agent":"Mozilla/5.0 (academic environmental analysis; Allen Coral Atlas WFS)"},timeout=(30,180))
                        if response.status_code in (401,403): raise PermissionError(f"Atlas WFS HTTP {response.status_code}; use the official download portal or retry from your own computer")
                        response.raise_for_status(); data=response.json()
                        if data.get("type")!="FeatureCollection" or not isinstance(data.get("features"),list): raise ValueError("Invalid WFS response")
                        break
                    except PermissionError: raise
                    except Exception:
                        if attempt==2: raise
                        time.sleep(3*(attempt+1))
            fs=data["features"]; matched=data.get("numberMatched",data.get("totalFeatures"))
            truncated=len(fs)>=5000 or (isinstance(matched,(int,float)) and matched>len(fs))
            if truncated:
                if depth>=5: raise RuntimeError(f"Atlas tile exceeds cap at max subdivision {bbox}")
                mx,my=(w+e)/2,(s+n)/2
                for tile in [(w,s,mx,my),(mx,s,e,my),(w,my,mx,n),(mx,my,e,n)]:fetch(*tile,depth+1)
                return
            if not target.exists():
                part=target.with_suffix(".part");part.write_text(json.dumps(data),encoding="utf-8");part.replace(target)
            with lock: records.append(dict(bbox=bbox,features=len(fs),tile_cache=target.name))
            for ft in fs:
                if not ft.get("geometry"):continue
                key=ft.get("id") or hashlib.sha256(json.dumps([ft.get("properties"),ft["geometry"]],sort_keys=True).encode()).hexdigest()
                with lock: features[key]=ft
            print("Atlas tile",bbox,len(fs),flush=True)
        tiles=[]
        for x in np.arange(west,east,.20):
            for y in np.arange(south,north,.20):
                t=(float(x),float(y),float(min(x+.2,east)),float(min(y+.2,north)))
                # Skip bounding-box corners outside the requested circle.
                if shp_transform(f,box(*t)).intersects(buffer):tiles.append(t)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for _ in pool.map(lambda t:fetch(*t),tiles):pass
        pd.DataFrame(records).sort_values("bbox").to_csv(out/"07_logs"/"atlas_tile_coverage.csv",index=False)
        if not features: raise ValueError("No WFS features; confirm coverage, no reef-area estimate reported")
        g=gpd.GeoDataFrame.from_features(list(features.values()),crs="EPSG:4326")
        (raw/"Verde_Island_Allen_Coral_Atlas_benthic_tiled.geojson").write_text(json.dumps({"type":"FeatureCollection","features":list(features.values())}),encoding="utf-8")
    if g.crs is None: raise ValueError("Atlas vector lacks CRS")
    if "class_name" not in g.columns: raise ValueError("Atlas vector must contain class_name (official benthic polygons, not geomorphic map)")
    g=g[g.class_name.notna()].to_crs(epsg=epsg)
    g.geometry=g.geometry.make_valid()
    g=g[g.intersects(buffer)].copy();g.geometry=g.geometry.intersection(buffer)
    g=g[g.geometry.area>0].copy()
    if g.empty: raise ValueError("No clipped benthic polygons; confirm coverage")
    # WFS occasionally returns identical geometry with different IDs.
    # Remove exact normalized geometry duplicates per class, then independently
    # validate union area. Small numerical topology slivers (<1e-8 of area or
    # 1 m²) are recorded rather than assigning arbitrary priorities.
    raw_feature_count=len(g); raw_area=float(g.geometry.area.sum()/1e6)
    g["geom_key"]=g.geometry.normalize().to_wkb()
    g=g.drop_duplicates(["class_name","geom_key"]).drop(columns="geom_key")
    dedup_count=len(g); dedup_area=float(g.geometry.area.sum()/1e6)
    g["area_km2"]=g.geometry.area/1e6
    sums=g.groupby("class_name").area_km2.sum()
    source_file=local if local else merged
    src_hash=digest(source_file) if source_file.is_file() else None
    cp=out/"07_logs"/"atlas_union_validation.json"
    cv=json.loads(cp.read_text()) if cp.exists() else {}
    if src_hash and cv.get("source_sha256")==src_hash and cv.get("clipped_feature_count")==raw_feature_count and cv.get("dedup_feature_count")==dedup_count:
        a=pd.Series(cv["class_union_area_km2"],dtype=float)
        union_area=float(cv["all_class_union_km2"])
    else:
        unions=g.groupby("class_name").geometry.apply(lambda x:x.union_all())
        from shapely.ops import unary_union
        a=unions.apply(lambda v:float(v.area/1e6))
        union_area=float(unary_union(list(unions)).area/1e6)
        cp.write_text(json.dumps({"source_sha256":src_hash,"clipped_feature_count":raw_feature_count,"dedup_feature_count":dedup_count,"class_union_area_km2":a.to_dict(),"all_class_union_km2":union_area,"validation_method":"Independent union after exact normalized WKB class deduplication, same 80 km UTM buffer."},indent=2),encoding="utf-8")
    if set(a.index)!=set(sums.index) or (sums-a).abs().sum()>max(.0001,union_area*1e-6):
        raise ValueError("Residual within-class overlapping polygon area is not negligible; inspect source before reporting")
    mapped=float(a.sum());proportion=a/mapped
    class_union_area=mapped; ambiguous_area=max(0.,mapped-union_area)
    if mapped<=0 or ambiguous_area>max(1e-6,mapped*1e-8):
        raise ValueError("Non-negligible cross-class overlap; resolve ambiguity before reporting")
    a=a.sort_values(ascending=False);a.index.name="class_name";proportion=proportion.reindex(a.index)
    pd.DataFrame([{"site":SITE,"clipped_feature_count":raw_feature_count,"exact_duplicate_features":raw_feature_count-dedup_count,"raw_polygon_sum_km2":raw_area,"exact_dedup_polygon_sum_km2":dedup_area,"within_class_union_sum_km2":class_union_area,"all_class_union_km2":union_area,"residual_cross_class_overlap_km2":ambiguous_area,"mapped_class_union_sum_km2":mapped}]).to_csv(out/"04_tables"/"atlas_overlap_QC.csv",index=False)
    a.rename("area_km2").to_frame().assign(percent_of_mapped_benthic_area=100*proportion).to_csv(out/"04_tables"/"allen_coral_atlas_benthic_classes_80km.csv")
    g.to_crs(4326).to_file(raw/"Verde_Island_Allen_Coral_Atlas_benthic_80km.gpkg",layer="benthic_80km",driver="GPKG")
    sr=g[g.class_name.isin(["Sand","Rubble"])]
    summary=dict(site=SITE,buffer_km=RADIUS,total_mapped_benthic_area_km2=mapped,shannon_h=-sum(proportion*np.log(proportion)),simpson_1_minus_d=1-sum(proportion**2),sand_rubble_area_km2=a.reindex(["Sand","Rubble"],fill_value=0).sum(),sand_rubble_percent_mapped=100*a.reindex(["Sand","Rubble"],fill_value=0).sum()/mapped,temporal_status="modern_snapshot")
    for cls,val in a.items():summary[re.sub(r"[^a-z0-9]+","_",cls.lower()).strip("_")+"_km2"]=val
    summary["source"]="local official benthic vector" if local else "Allen Coral Atlas benthic_data_verbose WFS"
    summary["mapped_area_union_km2"]=union_area
    summary["residual_cross_class_overlap_km2"]=ambiguous_area
    pd.DataFrame([summary]).to_csv(out/"04_tables"/"allen_coral_atlas_benthic_80km_summary.csv",index=False)
    fig,ax=plt.subplots(figsize=(9,8),layout="constrained")
    g.plot(ax=ax,column="class_name",categorical=True,legend=True,cmap="Set2")
    ax.plot(*buffer.exterior.xy,color="black");ax.set_aspect("equal");ax.set_title("Verde Island | Allen Coral Atlas mapped benthic habitats\nModern snapshot, not historical coral cover");ax.set_axis_off()
    fig.savefig(out/"05_figures"/"Fig_Allen_benthic_map_80km.png",dpi=300);fig.savefig(out/"05_figures"/"Fig_Allen_benthic_map_80km.pdf");plt.close(fig)
    # Standardized Script 14 100/250 m, 8-neighbour, 1/5/10 ha filtering.
    x0,y0,x1,y1=buffer.bounds; sx,sy=f(LON,LAT); rows=[]
    for res in [100,250]:
        shape=(math.ceil((y1-y0)/res),math.ceil((x1-x0)/res));tr=from_origin(x0,y1,res,res)
        mask=rasterize([(geom,1) for geom in sr.geometry],out_shape=shape,transform=tr,dtype="uint8",all_touched=False) if len(sr) else np.zeros(shape,dtype="uint8")
        mask &= rasterize([(buffer,1)],out_shape=shape,transform=tr,dtype="uint8")
        labels,n=ndimage.label(mask,np.ones((3,3),dtype=int));counts=np.bincount(labels.ravel());counts[0]=0
        for ha in [1,5,10]:
            keep=np.flatnonzero(counts*res**2/10000>=ha);keep=keep[keep!=0]; areas=counts[keep]*res**2/1e6
            filtered=np.isin(labels,keep); rr,cc=np.where(filtered)
            nearest=np.min(np.hypot(x0+(cc+.5)*res-sx,y1-(rr+.5)*res-sy))/1000 if len(rr) else np.nan
            if len(keep):
                cent=np.asarray(ndimage.center_of_mass(mask,labels,keep));cent_xy=np.column_stack((x0+(cent[:,1]+.5)*res,y1-(cent[:,0]+.5)*res))
                wm=float(np.average(np.hypot(cent_xy[:,0]-sx,cent_xy[:,1]-sy)/1000,weights=areas))
                nn=cKDTree(cent_xy).query(cent_xy,k=2)[0][:,1]/1000 if len(keep)>1 else np.array([np.nan])
            else: wm=np.nan;nn=np.array([np.nan])
            rows.append(dict(site=SITE,buffer_km=RADIUS,resolution_m=res,minimum_patch_area_ha=ha,raw_patch_count=n,filtered_patch_count=len(areas),total_candidate_area_km2=areas.sum(),largest_patch_area_km2=areas.max() if len(areas) else np.nan,largest_patch_fraction=areas.max()/areas.sum() if len(areas) else np.nan,nearest_patch_distance_km=nearest,mean_patch_area_km2=areas.mean() if len(areas) else np.nan,median_patch_area_km2=np.median(areas) if len(areas) else np.nan,patch_area_cv=areas.std(ddof=1)/areas.mean() if len(areas)>1 else np.nan,area_weighted_mean_patch_distance_km=wm,mean_nearest_neighbor_centroid_km=nn.mean(),median_nearest_neighbor_centroid_km=np.median(nn),raw_raster_candidate_area_km2=counts.sum()*res**2/1e6,primary=(res==100 and ha==5)))
    pd.DataFrame(rows).to_csv(out/"04_tables"/"sand_rubble_raster_patch_metrics_80km.csv",index=False)
    print(summary)
    (out/"07_logs"/"atlas_provenance.json").write_text(json.dumps({"source":str(local) if local else "https://allencoralatlas.org/geoserver/ows","layer":"coral-atlas:benthic_data_verbose","retrieved_utc":pd.Timestamp.now(tz="UTC").isoformat(),"local_sha256":digest(local) if local and local.is_file() else None,"merged_source_sha256":src_hash,"temporal_status":"modern_snapshot"},indent=2),encoding="utf-8")

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--source",type=Path,required=True,help="Original temporal_environmental_data project folder, read only")
    parser.add_argument("--out",type=Path,default=Path(__file__).resolve().parents[1])
    parser.add_argument("--stage",choices=["all","historical","bathymetry","atlas"],default="all")
    parser.add_argument("--atlas-vector",type=Path,help="Optional official benthic vector export covering whole 80 km AOI")
    parser.add_argument("--atlas-workers",type=int,choices=[1,2,3,4],default=3,help="Maximum concurrent WFS requests (default 3)")
    args=parser.parse_args();raw=args.source.resolve()/"01_raw";out=args.out.resolve()
    if out==args.source.resolve() or args.source.resolve() in out.parents: raise ValueError("Output must be separate from original project")
    for d in ("00_metadata","01_raw","03_extracted","04_tables","05_figures","07_logs"): (out/d).mkdir(parents=True,exist_ok=True)
    epsg,f,b,buffer=project(LAT,LON,RADIUS)
    (out/"00_metadata"/"Verde_Island_80km_buffer.geojson").write_text(json.dumps({"type":"FeatureCollection","features":[{"type":"Feature","properties":{"site":SITE,"radius_km":RADIUS},"geometry":mapping(shp_transform(b,buffer))}]}),encoding="utf-8")
    pd.DataFrame([dict(site=SITE,latitude=LAT,longitude=LON,radius_km=RADIUS,utm_epsg=epsg)]).to_csv(out/"00_metadata"/"sites.csv",index=False)
    sources=[];stages={}
    for name,fn in [("historical",lambda:historical_outputs(out,raw)[0]),("bathymetry",lambda:bathymetry(raw,out)),("atlas",lambda:atlas(out,args.atlas_vector,args.atlas_workers))]:
        if args.stage not in ("all",name):continue
        try:
            paths=fn() or [];sources.extend((name,Path(p)) for p in paths);stages[name]={"status":"complete"}
        except Exception as exc:
            traceback.print_exc();stages[name]={"status":"failed","error":str(exc)}
    if sources:
        pd.DataFrame([dict(stage=stage,source_path=str(p.relative_to(raw)),sha256=digest(p),source_repo_commit=COMMIT) for stage,p in sources]).to_csv(out/"07_logs"/f"source_manifest_{args.stage}.csv",index=False)
    (out/"07_logs"/f"run_status_{args.stage}.json").write_text(json.dumps(stages,indent=2),encoding="utf-8")
    print(json.dumps(stages,indent=2))
    return 1 if any(x["status"]!="complete" for x in stages.values()) else 0
if __name__=="__main__":sys.exit(main())

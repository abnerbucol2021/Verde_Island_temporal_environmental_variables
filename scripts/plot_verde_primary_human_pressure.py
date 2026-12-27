"""Run from any directory; --project points to Verde_Island_80km."""
import argparse
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
p=argparse.ArgumentParser()
p.add_argument("--project",type=Path,required=True)
p.add_argument("--out",type=Path)
args=p.parse_args()
out=args.out or args.project/"05_figures"
out.mkdir(parents=True,exist_ok=True)
pops=pd.read_csv(args.project/"04_tables/historical_environmental_change_early_vs_late.csv")
row=pops.loc[pops.variable.eq("population_80km")].iloc[0]
hab=pd.read_csv(args.project/"04_tables/allen_coral_atlas_benthic_80km_summary.csv").iloc[0]
area=float(hab.total_mapped_benthic_area_km2)
pop=np.array([row.early_mean,row.late_mean],dtype=float)
vals=pop/area
ratio=vals[1]/vals[0]
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"axes.spines.top":False,"axes.spines.right":False,"axes.spines.left":False,"axes.spines.bottom":False})
fig,ax=plt.subplots(figsize=(8,6.5))
fig.subplots_adjust(left=.19,right=.94,bottom=.25,top=.73)
fig.text(.05,.95,"Verde Island | Potential human pressure",fontsize=17,weight="bold",color="#162f3f",va="top")
fig.text(.05,.885,f"80 km radius • Fixed mapped benthic habitat: {area:,.2f} km²",fontsize=11.3,color="#40586a",va="top")
fig.text(.05,.83,f"Estimated population: {pop[0]/1e6:.2f} million → {pop[1]/1e6:.2f} million",fontsize=11,color="#40586a",va="top")
fig.text(.94,.765,f"{ratio:.2f}× increase (+{(ratio-1)*100:.1f}%)",fontsize=12.5,weight="bold",ha="right",color="#a24f21")
bars=ax.bar([0,1],vals,width=.48,color=["#377ca3","#ca7436"],zorder=3)
for i,b in enumerate(bars):
 ax.text(b.get_x()+b.get_width()/2,b.get_height()+800,f"{vals[i]:,.0f}",ha="center",va="bottom",weight="bold",fontsize=12,color="#182a37")
ax.set_xticks([0,1],["1900–1919","1999–2018"])
ax.set_ylim(0,34000)
ax.set_xlim(-.55,1.55)
ax.set_yticks([0,5000,10000,15000,20000,25000,30000])
ax.yaxis.set_major_formatter(FuncFormatter(lambda v,pos:f"{v:,.0f}"))
ax.set_ylabel("Persons per km² of mapped benthic habitat",labelpad=10)
ax.grid(axis="y",color="#d5e0e6",linewidth=.8,zorder=0)
ax.tick_params(axis="both",length=0,pad=8)
fig.text(.05,.145,"Historical and contemporary-era means use the same modern habitat area.",fontsize=10.1,color="#40586a")
fig.text(.05,.11,"The increase reflects population growth, not measured fishing effort or reef loss.",fontsize=10.1,color="#40586a",weight="bold")
fig.text(.05,.065,"Sources: ISIMIP3a historical total population; Allen Coral Atlas benthic habitat.",fontsize=9.5,color="#40586a")
fig.savefig(out/"Fig_Verde_Island_Human_Pressure_Primary_80km.png",dpi=300,facecolor="white")
print("Area:",area,"index:",vals.tolist(),"ratio:",ratio)

"""Allocate synthetic-grid outages to Texas service areas using prepared geographic weights."""
import csv
import hashlib
import html
import io
import json
import os
from pathlib import Path
import tempfile
from urllib.parse import quote
import zipfile
import numpy as np

GEOGRAPHY = Path(__file__).resolve().parent / "geography"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def publish(out,bus_ids,bus_mw,hours,*,label,start=None,realizations=1):
    """Publish time x bus MW, service MW, block-group MW and the per-period unmapped remainder."""
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    filepath=GEOGRAPHY/"crosswalk.npz"
    crosshash=hashlib.sha256(filepath.read_bytes()).hexdigest()
    with np.load(filepath) as f:g=dict(f)
    ids=np.asarray(bus_ids); bus_mw=np.asarray(bus_mw,dtype=float); hours=np.asarray(hours,dtype=float)
    require(ids.ndim==1 and len(np.unique(ids))==len(ids) and np.array_equal(np.sort(ids),g["bus_ids"]),
            "Supply all 2,000 unique ACTIVSg2000 electrical bus IDs.")
    require(bus_mw.shape==(len(hours),len(ids)) and len(hours)>0 and np.all(np.isfinite(hours)) and np.min(hours)>0,
            "Supply an interval-by-bus array and its positive interval durations in hours.")
    require(np.all(np.isfinite(bus_mw)) and bus_mw.min()>=-1e-6,"Invalid bus-level unserved MW.")
    require(isinstance(realizations,(int,np.integer)) and realizations>0,"Invalid realization count.")
    power=np.maximum(0,bus_mw[:,np.argsort(ids)])
    group=g["bus_site"];active=(g["base_mw"]>0)&(group>=0)
    areas=np.stack([np.bincount(group[active],weights=t[active],minlength=len(g["site_ids"])) for t in power])
    geo=np.stack([np.bincount(g["bg"],weights=t[g["site"]]*g["weight"],minlength=len(g["bg_ids"])) for t in areas])
    full_geo=np.stack([np.bincount(g["full_bg"],weights=t[g["full_site"]]*g["full_weight"],minlength=len(g["bg_ids"])) for t in areas])
    mapped=areas*g["mapped_fraction"]
    unresolved_bus=np.clip(1-np.where(active,g["mapped_fraction"][np.maximum(group,0)],0),0,1)
    leftover=power@unresolved_bus
    system=power.sum(1)
    extra=power[:,~active].sum(1)
    np.testing.assert_allclose(full_geo.sum(1)+extra,system,rtol=1e-10,atol=1e-7)
    np.testing.assert_allclose(geo.sum(1),mapped.sum(1),rtol=1e-10,atol=1e-7)
    np.testing.assert_allclose(geo.sum(1)+leftover,system,rtol=1e-10,atol=1e-7)
    summary=dict(label=label,realizations=int(realizations),intervals=len(hours),
        elapsed_hours=float(hours.sum()),start="" if start is None else str(start),crosswalk_sha256=crosshash,
        bus_count=len(ids),system_mwh=float(hours@system),geographic_mwh=float(hours@geo.sum(1)),
        unresolved_mwh=float(hours@leftover),peak_interval_system_mw=float(system.max()),
        complete_synthetic_mwh=float(hours@full_geo.sum(1)),outside_base_load_inventory_mwh=float(hours@extra),
        max_interval_accounting_error_mw=float(np.max(np.abs(system-leftover-geo.sum(1)))))
    edges=np.r_[0,np.cumsum(hours)]
    def intervals(z,name,idname,identifiers,array,support=None):
        with z.open(name,"w") as raw,io.TextIOWrapper(raw,encoding="utf-8",newline="") as f:
            w=csv.writer(f);w.writerow([idname,"unserved_MWh","peak_interval_MW",*[f"MW_from_hour_{a:g}" for a in edges[:-1]]])
            energy=hours@array;peak=array.max(0)
            for j,ident in enumerate(identifiers):
                if support is not None and not support[j]:w.writerow([ident,*([""]*(len(hours)+2))])
                else:w.writerow([ident,*[format(v,".12g") for v in (energy[j],peak[j],*array[:,j])]])
    def series(z):
        with z.open("Interval reconciliation.csv","w") as raw,io.TextIOWrapper(raw,encoding="utf-8",newline="") as f:
            w=csv.writer(f);w.writerow(["start_hour","end_hour","system_MW","territory_constrained_MW","territory_unresolved_MW","complete_synthetic_MW","outside_base_load_inventory_MW"])
            w.writerows(zip(edges[:-1],edges[1:],system,geo.sum(1),leftover,full_geo.sum(1),extra))
    # One indivisible archive always contains exact nodal arrays and their matching tables.
    with tempfile.TemporaryDirectory(dir=out) as folder:
        stage=Path(folder)
        with zipfile.ZipFile(stage/"Outage tables.zip","w",zipfile.ZIP_DEFLATED,compresslevel=5) as z:
            buf=io.BytesIO()
            np.savez_compressed(buf,bus_ids=g["bus_ids"],unserved_mw=power,interval_hours=hours)
            z.writestr("Bus intervals.npz",buf.getvalue())
            intervals(z,"Electrical buses.csv","bus_id",g["bus_ids"],power)
            intervals(z,"Service area electrical totals.csv","service_id",g["site_ids"],areas)
            intervals(z,"Service area mapped portion.csv","service_id",g["site_ids"],mapped,g["mapped_fraction"]>0)
            intervals(z,"Texas block groups.csv","geoid",g["bg_ids"],geo,g["bg_supported"])
            intervals(z,"Complete synthetic block groups.csv","geoid",g["bg_ids"],full_geo,g["full_supported"])
            series(z);z.writestr("Summary.json",json.dumps(summary,indent=2))
        write_view(stage/"Outage map.html",out,summary,edges,mapped,geo,areas,full_geo,system,leftover,extra)
        (stage/"Summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
        for name in ["Outage tables.zip","Outage map.html","Summary.json"]:
            os.replace(stage/name,out/name)
    return summary

def write_view(target,dest,summary,edges,mapped,geo,full_areas,full_geo,system,leftover,extra):
    def sparse(matrix):
        idx=np.flatnonzero(np.any(matrix>0,axis=0))
        return dict(index=idx.tolist(),mw=matrix[:,idx].T.tolist())
    records=dict(summary=summary,edges=edges.tolist(),sites=sparse(mapped),regions=sparse(geo),
                 fullsites=sparse(full_areas),fullregions=sparse(full_geo),system=system.tolist(),
                 unresolved=leftover.tolist(),full_unresolved=extra.tolist())
    view(target,dest,records)

def view(target,dest,records=None):
    # Relative links must start at the physical directory when a run uses a symlinked output path.
    dest=Path(dest).resolve()
    base=(GEOGRAPHY/("Map geometry "+records["summary"]["crosswalk_sha256"][:16]+".js") if records else GEOGRAPHY/"Map geometry.js")
    if not base.is_file():raise FileNotFoundError("Build the statewide map geometry before publishing results.")
    title=records["summary"]["label"] if records else "Texas synthetic-grid service coverage"
    body=(GEOGRAPHY/"viewer_template.html").read_text().replace("GEOMETRY_URL",quote(os.path.relpath(base,dest)))
    body=body.replace('<script src="'+quote(os.path.relpath(base,dest))+'"></script>', '<script>'+base.read_text()+'</script>')
    body=body.replace("MAP_TITLE",html.escape(title)).replace("/*RUN_DATA*/null",
          json.dumps(records,separators=(",",":"),allow_nan=False).replace("<","\\u003c"))
    target.write_text(body.replace("<!--RUN_LINKS-->",""), encoding="utf-8")

if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="Completed simulation results directory")
    args = parser.parse_args()
    summary = json.loads((args.run/"summary.json").read_text())
    with np.load(args.run/"grid_results.npz") as results:
        output = args.run/"Service map"
        draw_label = f" · {summary.get('realizations',1)} realization(s)" if summary['case'] in ('flood','wind','combined') else ""
        if summary.get('fragility'):
            draw_label = f" · {summary['fragility']}{draw_label}"
        publish(output, results["bus_ids"], results["unserved_mw"],
                np.full(len(results["unserved_mw"]),summary.get("dispatch_minutes",180)/60),
                label=f"Texas {summary['case']} · {summary['model'].upper()}{draw_label}",
                start=summary["start_utc"], realizations=summary.get("realizations",1))
    print(f"Open {output.resolve() / 'Outage map.html'}")

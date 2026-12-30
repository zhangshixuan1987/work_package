"""The central and eastern Pacific jet in E3SMv3 and in CMIP6 (``jupyter/hind_heatwave_2012`` notebook 19).

Question (``METHODS.md`` section 7f): is the 200 hPa jet over the central and eastern Pacific, which carries the wave
train to North America, too weak in E3SMv3, how soon does the bias appear in the hindcasts, and does it depend on the
horizontal resolution?

* Climatology: June means of every year of 2001-2014 on a common grid (1 deg latitude, 2 deg longitude), from ERA5,
  the free-running E3SMv3 AMIP members, and the prescribed-SST runs of CMIP6 (``amip``) and HighResMIP
  (``highresSST-present``), one member per model. Keeping the years gives an interval for each bias: the mean of the
  yearly June differences from ERA5 and its 5-95 % Student-t range (the years are paired: same observed SST).
* Resolution: the ``nominal_resolution`` of the files (``NOMINAL_FIX`` corrects wrong entries), and the families of
  ``FAMILIES`` run at two or more resolutions under the same protocol, compared year by year.
* Hindcasts: ensemble-mean U200 minus ERA5 on the same dates, averaged over the box, against the lead day.
"""
from __future__ import annotations

import re
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from util.heatwave_case import model_box, observed_box
from util.hind_case_io import cached_dataset

LAT, LON = np.arange(20.5, 70.0, 1.0), np.arange(101.0, 300.0, 2.0)
E3SM_NAMES = {"E3SM-1-0": "E3SMv1", "E3SM-2-0": "E3SMv2", "E3SM-2-0-NARRM": "E3SMv2-NARRM", "E3SM-2-1": "E3SMv2.1"}
V3 = "E3SMv3"
VERSIONS = ("E3SMv1", "E3SMv2", "E3SMv2.1", V3)
VERSION_COLORS = dict(zip(VERSIONS, ("#a1d99b", "#41ab5d", "#1b7837", "#00331a")))
NOMINAL_FIX = {                            # wrong entries of the files, from their grids (longitudes x latitudes)
    "MRI-AGCM3-2-H": 50.0,                 # says 25 km: 640 x 320
    "FGOALS-f3-H": 25.0,                   # says 100 km: 1440 x 720
    "INM-CM5-H": 50.0,                     # says 100 km: 540 x 360
    "GFDL-CM4C192": 50.0,                  # says 100 km: cubed sphere C192
    "INM-CM4-8": 250.0, "INM-CM5-0": 250.0,   # say 100 km: 180 x 120
    "CESM2-WACCM-FV2": 250.0,              # says 100 km: 144 x 96
}
HR = "highresSST-present"
FAMILIES = {                               # coarse to fine, all highresSST-present
    "ECMWF-IFS": ("ECMWF-IFS-LR", "ECMWF-IFS-HR"),
    "MRI-AGCM3-2": ("MRI-AGCM3-2-H", "MRI-AGCM3-2-S"),
    "CMCC-CM2": ("CMCC-CM2-HR4", "CMCC-CM2-VHR4"),
    "MPI-ESM1-2": ("MPI-ESM1-2-HR", "MPI-ESM1-2-XR"),
    "HadGEM3-GC31": ("HadGEM3-GC31-LM", "HadGEM3-GC31-MM", "HadGEM3-GC31-HM"),
    "EC-Earth3P": ("EC-Earth3P", "EC-Earth3P-HR"),
    "CNRM-CM6-1": ("CNRM-CM6-1", "CNRM-CM6-1-HR"),
    "IPSL-CM6A": ("IPSL-CM6A-LR", "IPSL-CM6A-ATM-HR"),
    "FGOALS-f3": ("FGOALS-f3-L", "FGOALS-f3-H"),
}


# ----------------------------------------------------------------------
# Readers (each returns (year, lat, lon) June means on the common grid)
# ----------------------------------------------------------------------
def _common(u: xr.DataArray) -> xr.DataArray:
    u = u.assign_coords(lon=u.lon % 360).sortby("lon").sortby("lat")
    u = u.sel(lat=slice(LAT[0] - 6, LAT[-1] + 6), lon=slice(LON[0] - 6, LON[-1] + 6))
    return u.interp(lat=LAT, lon=LON).astype("float32")


def _june(d: xr.DataArray, years) -> xr.DataArray:
    t = d.time.dt
    k = np.where(((t.month == 6) & (t.year >= years[0]) & (t.year <= years[1])).values)[0]
    return d.isel(time=k)


def _by_year(d: xr.DataArray) -> xr.DataArray:
    return d.groupby("time.year").mean("time")


def _era5_year(job) -> xr.DataArray:
    path, year = job
    with xr.open_dataset(path) as ds:
        u = ds["U200"].squeeze(drop=True).sel(time=slice(f"{year}-06-01", f"{year}-06-30"))
        return _common(u.mean("time").load()).expand_dims(year=[year])


def _amip_file(job):
    path, years = job
    with xr.open_dataset(path) as ds:
        u = _june(ds["U200"], years)
        return _by_year(_common(u.load())) if u.sizes["time"] else None


def _cmip_run(job):
    """One CMIP6 run: (info, June means) or (info with ``error``, None)."""
    path, years = job
    mip, _, model, exp, member = Path(path).parts[-7:-2]
    info = dict(mip=mip, model=model, exp=exp, member=member)
    try:
        out = []
        for f in _run_files(Path(path), years):
            with xr.open_dataset(f) as ds:
                u = ds["ua"]
                if "plev" not in u.dims:                                   # MPI-ESM1-2-XR: named lev
                    u = u.rename(lev="plev")
                info["km"] = NOMINAL_FIX.get(model, _km(ds.attrs.get("nominal_resolution", "")))
                k = int(np.abs(u.plev.values - 20000.0).argmin())
                if abs(float(u.plev[k]) - 20000.0) > 1:
                    raise ValueError("no 200 hPa level")
                u = _june(u.isel(plev=k, drop=True), years)
                if not u.sizes["time"]:
                    continue
                u = u.rename({a: b for a, b in (("latitude", "lat"), ("longitude", "lon")) if a in u.dims})
                if u["lat"].ndim != 1 or "lat" not in u.dims:
                    raise ValueError("not a latitude-longitude grid")
                out.append(_by_year(_common(u.load())))
        out = xr.concat(out, "year").sortby("year")
        if out.sizes["year"] != years[1] - years[0] + 1:
            raise ValueError(f"{out.sizes['year']} of {years[1] - years[0] + 1} years")
        if not np.isfinite(out.values).all():
            raise ValueError("missing values at 200 hPa")
        return info, out
    except Exception as err:   # reported by jet_climatology, the run is left out
        return {**info, "error": f"{type(err).__name__}: {err}"[:90]}, None


def _km(text: str) -> float:
    m = re.match(r"\s*([\d.]+)\s*(km)?", text)
    return np.nan if not m else (float(m[1]) if m[2] else 100.0 * float(m[1]))   # "1x1 degree" -> 100


def _run_files(var_dir: Path, years) -> list[Path]:
    """Files of one run's ``ua`` directory over ``years``: one grid (gr before gn), the latest version."""
    grids = sorted((g for g in var_dir.iterdir() if g.is_dir()), key=lambda g: (not g.name.startswith("gr"), g.name))
    for g in grids:
        for v in sorted((v for v in g.iterdir() if v.is_dir()), reverse=True):
            keep = []
            for f in sorted(v.glob("*.nc")):
                y = re.search(r"_(\d{4})\d\d-(\d{4})\d\d\.nc$", f.name)
                if y and int(y[1]) <= years[1] and int(y[2]) >= years[0]:
                    keep.append(f)
            if keep:
                return keep
    raise FileNotFoundError("no files in the mirror")


def _first_member(dirs, years):
    """The run with the lowest r, i, p, f indices that has files."""
    order = sorted(dirs, key=lambda p: tuple(int(x) for x in re.findall(r"\d+", p.parts[-3])))
    for p in order:
        try:
            _run_files(p, years)
            return p
        except FileNotFoundError:
            continue
    return order[0]


def find_runs(cmip6_root, years) -> list[Path]:
    """One ``ua`` directory per model and experiment (amip, highresSST-present) of the CMIP6 mirror."""
    groups: dict = {}
    for pat in ("CMIP/*/*/amip/*/Amon/ua", f"HighResMIP/*/*/{HR}/*/Amon/ua"):
        for p in Path(cmip6_root).glob(pat):
            groups.setdefault(p.parts[-7:-3], []).append(p)
    return [_first_member(d, years) for _, d in sorted(groups.items())]


def jet_climatology(cfg, *, cmip6_root, years=(2001, 2014), workers: int = 8):
    """June U200 of every year: ERA5, E3SMv3 AMIP (member mean) and every CMIP6 run. Returns (dataset with ``run``,
    table of the runs left out)."""
    p = cfg.paths
    obs = Path(p.observation_root) / "ERA5" / "1x1" / "daily"
    jobs = [(obs / f"ERA5.daily.en00.U200.{y}01-{y}12.nc", y) for y in range(years[0], years[1] + 1)]
    v3 = {c: [f for f in sorted((Path(p.amip_root) / c / "post/atm/180x360_aave/ts/6hourly/5yr").glob("U200_*.nc"))
              if int(f.name[5:9]) <= years[1] and int(f.name[12:16]) >= years[0]] for c in cfg.amip_cases}
    runs = find_runs(cmip6_root, years)
    with ProcessPoolExecutor(workers) as ex:
        era5 = ex.map(_era5_year, jobs)
        amip = {c: ex.map(_amip_file, [(f, years) for f in fs]) for c, fs in v3.items()}
        cmip = list(ex.map(_cmip_run, [(str(r), years) for r in runs]))
        era5 = xr.concat(list(era5), "year")
        members = [xr.concat([x for x in xs if x is not None], "year").sortby("year") for xs in amip.values()]
    e3sm = xr.concat(members, "member").mean("member")
    if e3sm.sizes["year"] != era5.sizes["year"]:
        raise ValueError(f"E3SMv3 AMIP covers {e3sm.sizes['year']} of {era5.sizes['year']} years")
    good = [(i, x) for i, x in cmip if x is not None]
    info = [dict(mip="CMIP", model=V3, exp="amip", member=f"{len(members)} members", km=100.0)] + [i for i, _ in good]
    fields = [e3sm] + [x for _, x in good]
    names = [f"{E3SM_NAMES.get(i['model'], i['model'])}|{i['exp']}" for i in info]
    ds = xr.Dataset({"U": xr.concat([f.drop_vars("height", errors="ignore") for f in fields], pd.Index(names, name="run"),
                                    coords="minimal", compat="override", join="override"), "era5": era5})
    for k in ("mip", "model", "exp", "member"):
        ds[f"{k}_name"] = ("run", [str(i[k]) for i in info])
    ds["km"] = ("run", [float(i.get("km", np.nan)) for i in info])
    left_out = pd.DataFrame([i for i, x in cmip if x is None], columns=["mip", "model", "exp", "member", "error"])
    return ds.transpose("run", "year", "lat", "lon"), left_out


def jet_dataset(case, *, cmip6_root, years=(2001, 2014), workers: int = 8):
    """``jet_climatology`` cached in the case's data folder: (dataset, table of the runs left out)."""
    from io import StringIO

    def build():
        ds, left_out = jet_climatology(case.cfg, cmip6_root=cmip6_root, years=years, workers=workers)
        ds.attrs["left_out"] = left_out.to_csv(index=False)
        return ds
    stamp = case.cfg.stamp("amip_cases") + f"jet3|{years}|{cmip6_root}"
    ds = cached_dataset(case.data_dir / "jet_june_u200.nc", build, stamp, force=case.force)
    return ds, pd.read_csv(StringIO(ds.attrs["left_out"]))


# ----------------------------------------------------------------------
# Statistics
# ----------------------------------------------------------------------
def box_mean(x: xr.DataArray, box: dict) -> xr.DataArray:
    b = x.sel(lat=slice(*box["lat"]), lon=slice(*box["lon"]))
    return b.weighted(np.cos(np.deg2rad(b.lat))).mean(("lat", "lon"))


def _t_interval(d: np.ndarray, axis: int = -1):
    """Mean and half-width of its 5-95 % Student-t interval along the years."""
    from scipy.stats import t
    n = d.shape[axis]
    return d.mean(axis), t.ppf(0.95, n - 1) * d.std(axis, ddof=1) / np.sqrt(n)


def bias_table(ds: xr.Dataset, box: dict) -> pd.DataFrame:
    """June bias of every run in ``box``: mean, 5-95 % interval over the years, jet speed and latitude of the maximum
    of the box's longitude mean."""
    d = (box_mean(ds.U, box) - box_mean(ds.era5, box)).transpose("run", "year").values
    m, h = _t_interval(d)
    prof = ds.U.mean("year").sel(lon=slice(*box["lon"])).mean("lon")
    out = pd.DataFrame(dict(run=ds.run.values, name=[r.split("|")[0] for r in ds.run.values], mip=ds.mip_name.values,
                            exp=ds.exp_name.values, member=ds.member_name.values, km=ds.km.values, bias=m, lo=m - h,
                            hi=m + h, jet_max=prof.max("lat").values, jet_lat=prof.lat.values[prof.argmax("lat").values]))
    return out.sort_values("bias", ignore_index=True)


def family_table(ds: xr.Dataset, box: dict) -> pd.DataFrame:
    """Each step to a finer grid within a family: change of the June wind (fine minus coarse, paired years, 5-95 %),
    the two biases, and the verdict on |bias|."""
    u, o = box_mean(ds.U, box), box_mean(ds.era5, box)
    rows = []
    for fam, models in FAMILIES.items():
        have = [m for m in models if f"{m}|{HR}" in ds.run.values]
        for a, b in zip(have[:-1], have[1:]):
            ua, ub = u.sel(run=f"{a}|{HR}").values, u.sel(run=f"{b}|{HR}").values
            m, h = _t_interval(ub - ua)
            ba, bb = (ua - o.values).mean(), (ub - o.values).mean()
            verdict = "no clear change" if m - h <= 0 <= m + h else ("smaller bias" if abs(bb) < abs(ba) else "larger bias")
            rows.append(dict(family=fam, coarse=a, fine=b, km_coarse=float(ds.km.sel(run=f"{a}|{HR}")),
                             km_fine=float(ds.km.sel(run=f"{b}|{HR}")), bias_coarse=ba, bias_fine=bb, change=m,
                             lo=m - h, hi=m + h, verdict=verdict))
    return pd.DataFrame(rows)


def hindcast_jet(case, box: dict, configs) -> xr.Dataset:
    """Ensemble-mean U200 of ``box`` by (config, init, lead) and ERA5 on the same dates (``obs``)."""
    cfg, p = case.cfg, case.cfg.paths
    b = {k: tuple(v) for k, v in box.items()}
    last = pd.Timestamp(max(case.inits)) + pd.Timedelta(days=cfg.n_days - 1)
    obs = box_mean(observed_box("U200", str(pd.Timestamp(min(case.inits)).date()), str(last.date()), b,
                                observation_root=p.observation_root), box)
    mod, ob = [], []
    for c in configs:
        x = model_box(c, cfg.season, "U200", case.members[c], b,
                      n_days=cfg.n_days, data_root=p.input_data_root, land_support_dir=p.land_support_dir,
                      workers=cfg.workers, inits=case.inits)
        mod.append(box_mean(x, box).mean("member"))
    mod = xr.concat(mod, pd.Index(list(configs), name="config"), coords="minimal", compat="override")
    for i in mod.init.values:
        t = pd.Timestamp(i) + pd.to_timedelta(np.arange(mod.sizes["lead"]), unit="D")
        ob.append(obs.sel(time=t).values)
    return xr.Dataset({"U": mod.reset_coords(drop=True), "obs": (("init", "lead"), np.array(ob))})


def hindcast_dataset(case, box: dict, configs) -> xr.Dataset:
    """``hindcast_jet`` cached in the case's data folder."""
    stamp = case.metrics_stamp + f"jet_hind1|{box}|{list(configs)}"
    return cached_dataset(case.data_dir / "jet_hindcast.nc", lambda: hindcast_jet(case, box, configs), stamp,
                          force=case.force)


def hindcast_bias_table(h: xr.Dataset, windows: dict) -> pd.DataFrame:
    """Mean U200 error per configuration and lead window: every start and their mean."""
    e = h.U - h.obs
    rows = []
    for c in e.config.values:
        for name, (a, b) in windows.items():
            v = e.sel(config=c, lead=slice(a, b)).mean("lead")
            rows.append(dict(config=str(c), window=name, mean=float(v.mean()),
                             **{str(i)[:10]: float(x) for i, x in zip(v.init.values, v.values)}))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------
# Figure
# ----------------------------------------------------------------------
def _map(ax, bias, dots, era5, box, levels, title, fs):
    import cartopy.crs as ccrs
    pc = ccrs.PlateCarree()
    m = ax.contourf(bias.lon, bias.lat, bias, levels=levels, cmap="RdBu_r", extend="both", transform=pc)
    c = ax.contour(era5.lon, era5.lat, era5, levels=np.arange(15, 61, 5), colors="k", linewidths=1.1, transform=pc)
    ax.clabel(c, levels=[20, 30, 40], fontsize=0.75 * fs("tick"), fmt="%d")
    y, x = np.where(dots.values[::3, ::3])
    ax.scatter(bias.lon.values[::3][x], bias.lat.values[::3][y], s=5, c="0.25", lw=0, transform=pc)
    ax.coastlines(lw=0.7, color="0.35")
    (a, b), (w, e) = box["lat"], box["lon"]
    ax.plot([w, e, e, w, w], [a, a, b, b, a], color="k", lw=3, transform=pc)
    ax.set_extent([LON[0], LON[-1], LAT[0], LAT[-1]], crs=pc)
    ax.set_xticks([120, 160, 200, 240, 280], crs=pc)
    ax.set_xticklabels(["120E", "160E", "160W", "120W", "80W"])
    ax.set_yticks([30, 45, 60], crs=pc)
    ax.set_yticklabels(["30N", "45N", "60N"])
    ax.set_aspect("auto")
    ax.grid(False)
    ax.set_title(title, loc="left")
    return m


def plot_jet(ds: xr.Dataset, table: pd.DataFrame, fam: pd.DataFrame, h: xr.Dataset, *, box: dict, labels: dict,
             styles: dict, show_configs, smooth: int = 5, max_lead: int = 45, vmax: float = 8.0, figsize=None):
    """Six panels: June U200 bias maps (E3SMv3, CMIP6 mean), the jet profile, the hindcast error against lead, the bias
    of every model against its resolution, and the families run at several resolutions."""
    import cartopy.crs as ccrs
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from util.fcst_init_plotting import LEGEND_BOX, fig_size, fs
    fig = plt.figure(figsize=figsize or fig_size(13.0, 13.6), layout="constrained")
    gs = fig.add_gridspec(4, 2, height_ratios=[1.0, 1.1, 1.35, 0.01])
    grey, e5 = "0.45", "k"

    # (a, b) maps
    mean5 = ds.era5.mean("year")
    d3 = (ds.U.sel(run=f"{V3}|amip") - ds.era5).transpose("year", "lat", "lon")
    m, hw = _t_interval(d3.values, axis=0)
    cm = ds.U.sel(run=[r for r, x, n in zip(ds.run.values, ds.exp_name.values, ds.mip_name.values)
                       if x == "amip" and not r.startswith("E3SM")]).mean("year") - mean5
    lev = [x for x in np.arange(-vmax, vmax + 0.1, 1.0) if abs(x) > 0.01]
    pc = ccrs.PlateCarree(central_longitude=200)
    axm = [fig.add_subplot(gs[0, k], projection=pc) for k in (0, 1)]
    _map(axm[0], mean5.copy(data=m), mean5.copy(data=np.abs(m) > hw), mean5, box, lev, f"(a) {V3} minus ERA5, June", fs)
    agree = (np.sign(cm) == np.sign(cm.mean("run"))).mean("run") >= 0.8
    im = _map(axm[1], cm.mean("run"), agree, mean5, box, lev, f"(b) CMIP6 mean ({cm.sizes['run']} models) minus ERA5", fs)
    cb = fig.colorbar(im, ax=axm, orientation="vertical", pad=0.01, aspect=16, shrink=0.95)
    cb.set_ticks([-8, -6, -4, -2, 2, 4, 6, 8])
    cb.set_label("U200 bias (m s$^{-1}$)")

    # (c) profile
    ax = fig.add_subplot(gs[1, 0])
    prof = ds.U.mean("year").sel(lon=slice(*box["lon"])).mean("lon")
    others = prof.sel(run=cm.run)
    ax.fill_between(prof.lat, others.quantile(0.1, "run"), others.quantile(0.9, "run"), color="0.82", lw=0)
    for v in VERSIONS:
        if f"{v}|amip" in ds.run.values:
            ax.plot(prof.lat, prof.sel(run=f"{v}|amip"), color=VERSION_COLORS[v], lw=4 if v == V3 else 2.8)
    ax.plot(prof.lat, mean5.sel(lon=slice(*box["lon"])).mean("lon"), color=e5, lw=4)
    ax.axvspan(*box["lat"], color="gold", alpha=0.25, lw=0)
    ax.set(xlim=(20, 65), xticks=[20, 30, 40, 50, 60], ylabel="U200 (m s$^{-1}$)")
    ax.set_xticklabels(["20N", "30N", "40N", "50N", "60N"])
    ax.set_title("(c) June jet, mean of 180-110W", loc="left")

    # (d) hindcast error against lead
    ax = fig.add_subplot(gs[1, 1])
    e = (h.U - h.obs).rolling(lead=smooth, center=True, min_periods=smooth).mean().sel(lead=slice(1, max_lead))
    for c in show_configs:
        x, col = e.sel(config=c), styles[c]["color"]
        ax.fill_between(x.lead, x.min("init"), x.max("init"), color=col, alpha=0.13, lw=0)
        ax.plot(x.lead, x.mean("init"), color=col, lw=3.6)
    v3b = float(table.set_index("run").bias[f"{V3}|amip"])
    ax.axhline(0, color="k", lw=1.2)
    ax.axhline(v3b, color=VERSION_COLORS[V3], lw=2.6, ls="--")
    ax.set(xlim=(1, max_lead), ylabel="U200 error (m s$^{-1}$)", xlabel="lead (week)")
    ax.set_xticks(np.arange(4, max_lead, 7))
    ax.set_xticklabels([str(k + 1) for k in range(len(np.arange(4, max_lead, 7)))])
    ax.set_title("(d) 2012 hindcasts, boxed region", loc="left")

    # (e) every model against its resolution
    ax = fig.add_subplot(gs[2, 0])
    kms = [250.0, 100.0, 50.0, 25.0]
    t = table.copy()
    t["cat"] = [int(np.argmin([abs(np.log(k / q)) for q in kms])) if np.isfinite(k) else -1 for k in t.km]
    for k in range(len(kms)):
        for mip, off, face in (("CMIP", -0.2, grey), ("HighResMIP", 0.2, "white")):
            g = t[(t.cat == k) & (t.mip == mip) & ~t.name.str.startswith("E3SM")]
            j = np.resize([-0.11, 0.0, 0.11], len(g))
            ax.scatter(k + off + j, g.bias, s=90, facecolor=face, edgecolor=grey, lw=1.8, zorder=3)
            if len(g) > 2:
                ax.plot([k + off - 0.17, k + off + 0.17], [g.bias.median()] * 2, color="k", lw=3.5, zorder=4)
    g = t[t.name.isin(VERSIONS) & (t.exp == "amip")].set_index("name")
    for v, dx in zip(VERSIONS, (0.02, 0.02, 0.02, 0.02)):
        if v in g.index:
            ax.scatter(1 + dx, g.bias[v], s=230, marker="D", color=VERSION_COLORS[v], edgecolor="w", lw=1.5, zorder=6)
    ax.axhline(0, color="k", lw=1.2)
    ax.set_xticks(range(len(kms)))
    ax.set_xticklabels(["250 km\nor coarser", "100 km", "50 km", "25 km"])
    ax.set(xlim=(-0.5, len(kms) - 0.5), ylabel="June U200 bias (m s$^{-1}$)")
    ax.set_title("(e) Bias by nominal resolution", loc="left")

    # (f) families
    ax = fig.add_subplot(gs[2, 1])
    b = table.set_index("run")
    order = fam.groupby("family", sort=False).agg(first=("bias_coarse", "first"), last=("bias_fine", "last"))
    order = (order["last"] - order["first"]).sort_values().index      # largest improvement on top
    ramp = {250.0: "#c6dbef", 100.0: "#6baed6", 50.0: "#2171b5", 25.0: "#08306b"}
    for y, name in enumerate(order):
        runs = [f"{q}|{HR}" for q in FAMILIES[name] if f"{q}|{HR}" in b.index]
        ys = y + 0.17 * np.linspace(1, -1, len(runs))          # coarse above fine
        ax.plot([b.bias[r] for r in runs], ys, color="0.6", lw=3, zorder=1)
        for r, yy in zip(runs, ys):
            ax.errorbar(b.bias[r], yy, xerr=[[b.bias[r] - b.lo[r]], [b.hi[r] - b.bias[r]]], color=ramp[b.km[r]], ms=13,
                        fmt="o", mec="k", mew=1.2, elinewidth=2.4, capsize=0, zorder=3)
    ax.axvline(0, color="k", lw=1.2)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order)
    ax.set_ylim(-0.6, len(order) - 0.4)
    ax.set_xlabel("June U200 bias (m s$^{-1}$)")
    ax.set_title("(f) Same model at different resolutions", loc="left")

    dot = lambda c, **k: Line2D([], [], marker="o", ls="", ms=12, mec="k", color=c, **k)
    H = [(Line2D([], [], color=e5, lw=4), "ERA5")]
    H += [(Line2D([], [], color=VERSION_COLORS[v], lw=4, marker="D", ms=11, mec="w"), v) for v in VERSIONS]
    H += [(Line2D([], [], color=VERSION_COLORS[V3], lw=2.6, ls="--"), f"{V3} June bias")]
    H += [(Line2D([], [], color=styles[c]["color"], lw=3.6), labels[c]) for c in show_configs]
    H += [(Patch(color="0.82"), "CMIP6, 10-90 %"), (Line2D([], [], marker="o", ls="", ms=10, color=grey), "CMIP6 model"),
          (Line2D([], [], marker="o", ls="", ms=10, mfc="w", mec=grey, mew=1.8), "HighResMIP model"),
          (Line2D([], [], color="k", lw=3.5), "median")]
    H += [(dot(c), f"{int(k)} km") for k, c in ramp.items()]
    fig.legend([a for a, _ in H], [b for _, b in H], loc="outside lower center", ncol=4, fontsize=fs("legend") * 0.9, **LEGEND_BOX)
    return fig

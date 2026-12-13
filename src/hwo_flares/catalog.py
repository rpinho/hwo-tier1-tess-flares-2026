"""NASA ExEP HWO Tier-1 star catalog & MAST TESS 2-minute SPOC fetcher."""
from __future__ import annotations

import csv
import io
import json
import re
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Iterable
import requests


NEA_TAP_URL = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
MAST_INVOKE_URL = "https://mast.stsci.edu/api/v0/invoke"
MAST_DOWNLOAD_URL = "https://mast.stsci.edu/api/v0.1/Download/file"


@dataclass
class StarRecord:
    star_name: str
    hd_name: str
    hip_name: str
    tic_id: str
    role: str              # "HWO_TIER1", "POS_CONTROL", "NEG_CONTROL"
    target_group: str      # "A", "CONTROL"
    spectype: str
    teff_k: float
    r_star_rsun: float
    log_lum: float
    a_eei_au: float
    dist_pc: float
    log_rhk: float | None
    vmag: float | None

    def to_dict(self) -> dict:
        return asdict(self)


def _parse_float(val: str | None, default: float | None = None) -> float | None:
    if val is None:
        return default
    s = str(val).strip()
    if not s:
        return default
    try:
        return float(s)
    except ValueError:
        return default


def extract_tic_id(raw_tic_field: str) -> str:
    """Extract numeric TIC ID from NEA HTML link or plain string."""
    m = re.search(r"TIC\s*(\d+)", str(raw_tic_field))
    if m:
        return m.group(1)
    m2 = re.search(r"(\d+)", str(raw_tic_field))
    return m2.group(1) if m2 else ""


def fetch_hwo_tier1_catalog(cache_csv: Path | None = None) -> list[StarRecord]:
    """Fetch official NASA ExEP HWO Tier-1 (target_group='A') stars from NEA TAP."""
    if cache_csv is not None and cache_csv.exists():
        text = cache_csv.read_text(encoding="utf-8")
    else:
        r = requests.get(
            NEA_TAP_URL,
            params={
                "query": "select * from DI_STARS_EXEP where target_group='A'",
                "format": "csv",
            },
            timeout=60,
        )
        r.raise_for_status()
        text = r.text
        if cache_csv is not None:
            cache_csv.parent.mkdir(parents=True, exist_ok=True)
            cache_csv.write_text(text, encoding="utf-8")

    rows = list(csv.DictReader(io.StringIO(text)))
    stars: list[StarRecord] = []
    for row in rows:
        tic = extract_tic_id(row.get("tic_id", ""))
        hd = row.get("hd_name", "").strip()
        hip = row.get("hip_name", "").strip()
        name = hd or hip or f"TIC {tic}"
        teff = _parse_float(row.get("st_teff"), 5778.0)
        rad = _parse_float(row.get("st_rad"), 1.0)
        log_l = _parse_float(row.get("st_lum"), 0.0)
        a_eei = _parse_float(row.get("st_eei_orbsep"))
        if a_eei is None or a_eei <= 0:
            a_eei = float(10.0 ** (0.5 * log_l))
        dist = _parse_float(row.get("sy_dist"), 10.0)
        stars.append(
            StarRecord(
                star_name=name,
                hd_name=hd,
                hip_name=hip,
                tic_id=tic,
                role="HWO_TIER1",
                target_group="A",
                spectype=row.get("st_spectype", "").strip(),
                teff_k=float(teff),
                r_star_rsun=float(rad),
                log_lum=float(log_l),
                a_eei_au=float(a_eei),
                dist_pc=float(dist),
                log_rhk=_parse_float(row.get("st_log_rhk")),
                vmag=_parse_float(row.get("sy_vmag")),
            )
        )
    # Deterministic ordering by numeric TIC ID
    stars.sort(key=lambda s: int(s.tic_id) if s.tic_id.isdigit() else 0)
    return stars


def get_control_stars() -> list[StarRecord]:
    """Return pre-registered positive and negative control stars (outside HWO Tier A).

    Parameters from TIC v8 / Plavchan+2020 (AU Mic) / Metcalfe+2015 (16 Cyg A/B) /
    Melendez & Ramirez 2007 (HD 101364) / Rivera+2010 (HD 1461).
    """
    return [
        StarRecord(
            star_name="AU Mic",
            hd_name="HD 197481",
            hip_name="HIP 102409",
            tic_id="441420236",
            role="POS_CONTROL",
            target_group="CONTROL",
            spectype="M1Ve",
            teff_k=3700.0,
            r_star_rsun=0.75,
            log_lum=-1.046,
            a_eei_au=0.30,
            dist_pc=9.72,
            log_rhk=-4.10,
            vmag=8.63,
        ),
        StarRecord(
            star_name="16 Cyg A",
            hd_name="HD 186408",
            hip_name="HIP 96895",
            tic_id="27533341",
            role="NEG_CONTROL",
            target_group="CONTROL",
            spectype="G1.5V",
            teff_k=5778.0,
            r_star_rsun=1.25,
            log_lum=0.196,
            a_eei_au=1.25,
            dist_pc=21.14,
            log_rhk=-5.06,
            vmag=5.95,
        ),
        StarRecord(
            star_name="16 Cyg B",
            hd_name="HD 186427",
            hip_name="HIP 96901",
            tic_id="27533327",
            role="NEG_CONTROL",
            target_group="CONTROL",
            spectype="G3V",
            teff_k=5747.0,
            r_star_rsun=1.13,
            log_lum=0.097,
            a_eei_au=1.12,
            dist_pc=21.14,
            log_rhk=-5.08,
            vmag=6.20,
        ),
        StarRecord(
            star_name="HD 101364",
            hd_name="HD 101364",
            hip_name="HIP 56948",
            tic_id="142862936",
            role="NEG_CONTROL",
            target_group="CONTROL",
            spectype="G5V",
            teff_k=5795.0,
            r_star_rsun=1.02,
            log_lum=0.021,
            a_eei_au=1.02,
            dist_pc=64.0,
            log_rhk=-4.96,
            vmag=8.67,
        ),
        StarRecord(
            star_name="HD 1461",
            hd_name="HD 1461",
            hip_name="HIP 1499",
            tic_id="37748347",
            role="NEG_CONTROL",
            target_group="CONTROL",
            spectype="G3V",
            teff_k=5739.0,
            r_star_rsun=1.13,
            log_lum=0.095,
            a_eei_au=1.12,
            dist_pc=23.44,
            log_rhk=-5.03,
            vmag=6.46,
        ),
    ]


def deduplicate_spoc_products(rows: list[dict]) -> dict[str, list[dict]]:
    """Filter MAST CAOM rows to canonical 2-minute SPOC _lc.fits, deduplicated by (tic, sector).

    Regression-tested against duplicate sector entries (e.g., TIC 27533341 sector 55
    returning multiple pipeline/dataURL entries).
    """
    best: dict[tuple[str, int], dict] = {}
    for row in rows:
        expt = row.get("t_exptime")
        if expt is None or not (100.0 <= float(expt) <= 150.0):
            continue
        url = str(row.get("dataURL") or "")
        if not url.endswith("_lc.fits"):
            continue
        tic = str(row.get("target_name", "")).strip()
        seq = row.get("sequence_number")
        if not tic or seq is None:
            continue
        sector = int(seq)
        key = (tic, sector)
        # Deterministic tie-breaker: keep lexicographically highest obs_id / dataURL
        # (newer pipeline revision string if multiple exist)
        if key not in best or url > str(best[key].get("dataURL", "")):
            best[key] = {
                "tic_id": tic,
                "sector": sector,
                "obs_id": str(row.get("obs_id", "")),
                "dataURL": url,
                "t_exptime": float(expt),
            }

    by_tic: dict[str, list[dict]] = {}
    for (tic, _sec), item in sorted(best.items(), key=lambda kv: (kv[0][0], kv[0][1])):
        by_tic.setdefault(tic, []).append(item)
    return by_tic


def query_mast_spoc_2min(tic_ids: Iterable[str]) -> dict[str, list[dict]]:
    """Query MAST CAOM for 2-minute SPOC light curve products for a list of TIC IDs."""
    tic_list = [str(t).strip() for t in tic_ids if str(t).strip()]
    if not tic_list:
        return {}
    payload = {
        "service": "Mast.Caom.Filtered",
        "format": "json",
        "params": {
            "columns": "obs_id,target_name,dataproduct_type,obs_collection,provenance_name,t_exptime,dataURL,sequence_number",
            "filters": [
                {"paramName": "obs_collection", "values": ["TESS"]},
                {"paramName": "provenance_name", "values": ["SPOC"]},
                {"paramName": "dataproduct_type", "values": ["timeseries"]},
                {"paramName": "target_name", "values": tic_list},
            ],
        },
    }
    resp = requests.post(
        MAST_INVOKE_URL,
        data={"request": json.dumps(payload)},
        timeout=90,
    )
    resp.raise_for_status()
    data = resp.json()
    return deduplicate_spoc_products(data.get("data", []))


def download_spoc_fits(
    data_url: str,
    dest_dir: Path,
    timeout: int = 90,
) -> Path:
    """Download a single MAST SPOC FITS file to dest_dir (idempotent cache)."""
    dest_dir.mkdir(parents=True, exist_ok=True)
    fname = Path(data_url).name
    out_path = dest_dir / fname
    if out_path.exists() and out_path.stat().st_size > 10_000:
        return out_path
    r = requests.get(
        MAST_DOWNLOAD_URL,
        params={"uri": data_url},
        timeout=timeout,
    )
    r.raise_for_status()
    tmp_path = out_path.with_suffix(".fits.tmp")
    tmp_path.write_bytes(r.content)
    tmp_path.replace(out_path)
    return out_path

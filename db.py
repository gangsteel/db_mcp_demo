"""SQLite database for pharmaceutical drug degradation parameters and saved what-if scenarios."""

from __future__ import annotations

import json
import os
import sqlite3
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

DEFAULT_DB_PATH = Path(__file__).resolve().parent / "data" / "drugs.db"

SEED_DRUGS: list[dict[str, Any]] = [
    {
        "id": "aspirin",
        "name": "Aspirin (Acetylsalicylic Acid)",
        "formulation": "Oral Tablet (325 mg)",
        "pathway": "Ester hydrolysis to salicylic acid",
        "reaction_order": 1,
        "k_ref": 0.000145,  # ~24 months t90 at 25 C / 60% RH
        "t_ref_c": 25.0,
        "ea_kj_mol": 79.5,
        "rh_ref": 60.0,
        "b_rh": 0.045,
        "ph_opt": 2.5,
        "alpha_ph": 0.35,
        "spec_limit_pct": 90.0,
        "default_temp_c": 25.0,
        "default_rh": 60.0,
        "default_ph": 2.5,
        "notes": "Highly moisture-sensitive ester; hydrolysis accelerates sharply with humidity and elevated pH.",
    },
    {
        "id": "amoxicillin",
        "name": "Amoxicillin Trihydrate",
        "formulation": "Reconstituted Oral Suspension (250 mg/5 mL)",
        "pathway": "Beta-lactam ring hydrolysis",
        "reaction_order": 1,
        "k_ref": 0.0075,  # ~14 days t90 at 25 C, ~4-6 weeks refrigerated
        "t_ref_c": 25.0,
        "ea_kj_mol": 68.0,
        "rh_ref": 60.0,
        "b_rh": 0.015,
        "ph_opt": 6.0,
        "alpha_ph": 0.55,
        "spec_limit_pct": 90.0,
        "default_temp_c": 5.0,
        "default_rh": 60.0,
        "default_ph": 6.0,
        "notes": "Reconstituted suspension has limited stability; refrigeration significantly extends usable life.",
    },
    {
        "id": "insulin_glargine",
        "name": "Insulin Glargine",
        "formulation": "Injectable Solution (100 U/mL)",
        "pathway": "Deamidation & fibril aggregation",
        "reaction_order": 1,
        "k_ref": 0.00011,  # ~31 months at 5 C
        "t_ref_c": 5.0,
        "ea_kj_mol": 105.0,
        "rh_ref": 50.0,
        "b_rh": 0.0,
        "ph_opt": 4.0,
        "alpha_ph": 0.70,
        "spec_limit_pct": 95.0,
        "default_temp_c": 5.0,
        "default_rh": 50.0,
        "default_ph": 4.0,
        "notes": "Cold-chain biologic with high activation energy; very sensitive to thermal excursions above 25 C.",
    },
    {
        "id": "ascorbic_acid",
        "name": "Ascorbic Acid (Vitamin C)",
        "formulation": "Aqueous Oral Solution (100 mg/mL)",
        "pathway": "Aerobic oxidation to dehydroascorbic acid",
        "reaction_order": 0,
        "k_ref": 0.028,  # 0th order: % potency lost per day at 25 C (~357 days to 90%)
        "t_ref_c": 25.0,
        "ea_kj_mol": 62.0,
        "rh_ref": 60.0,
        "b_rh": 0.02,
        "ph_opt": 3.5,
        "alpha_ph": 0.45,
        "spec_limit_pct": 90.0,
        "default_temp_c": 25.0,
        "default_rh": 60.0,
        "default_ph": 3.5,
        "notes": "Exhibits apparent zero-order oxidation in oxygen-limited solutions; degrades rapidly above pH 5.",
    },
    {
        "id": "epinephrine",
        "name": "Epinephrine",
        "formulation": "Auto-Injector Solution (1 mg/mL)",
        "pathway": "Auto-oxidation & racemization",
        "reaction_order": 1,
        "k_ref": 0.00019,  # ~18 months t90 at 25 C
        "t_ref_c": 25.0,
        "ea_kj_mol": 88.0,
        "rh_ref": 50.0,
        "b_rh": 0.0,
        "ph_opt": 3.4,
        "alpha_ph": 0.80,
        "spec_limit_pct": 90.0,
        "default_temp_c": 25.0,
        "default_rh": 50.0,
        "default_ph": 3.4,
        "notes": "Sealed sterile solution sensitive to heat and alkaline pH shift; commonly exposed to car/bag heat excursions.",
    },
    {
        "id": "ibuprofen",
        "name": "Ibuprofen",
        "formulation": "Film-Coated Tablet (200 mg)",
        "pathway": "Oxidative decarboxylation (slow)",
        "reaction_order": 1,
        "k_ref": 0.000058,  # ~60 months t90 at 25 C / 60% RH
        "t_ref_c": 25.0,
        "ea_kj_mol": 92.0,
        "rh_ref": 60.0,
        "b_rh": 0.018,
        "ph_opt": 4.5,
        "alpha_ph": 0.15,
        "spec_limit_pct": 90.0,
        "default_temp_c": 25.0,
        "default_rh": 60.0,
        "default_ph": 4.5,
        "notes": "Chemically robust solid oral dosage form with long ambient shelf life.",
    },
    {
        "id": "omeprazole",
        "name": "Omeprazole",
        "formulation": "Delayed-Release Capsule (20 mg)",
        "pathway": "Acid-catalyzed rearrangement",
        "reaction_order": 1,
        "k_ref": 0.00013,  # ~26 months at 25 C / 60% RH
        "t_ref_c": 25.0,
        "ea_kj_mol": 84.0,
        "rh_ref": 60.0,
        "b_rh": 0.052,
        "ph_opt": 8.0,
        "alpha_ph": 0.90,
        "spec_limit_pct": 90.0,
        "default_temp_c": 25.0,
        "default_rh": 60.0,
        "default_ph": 8.0,
        "notes": "Extremely acid-labile and moisture-sensitive; requires alkaline microenvironment and desiccant packaging.",
    },
]


def resolve_db_path(db_path: str | Path | None = None) -> Path:
    if db_path is not None:
        return Path(db_path)
    env_path = os.environ.get("DB_MCP_PATH")
    if env_path:
        return Path(env_path)
    return DEFAULT_DB_PATH


def get_connection(db_path: str | Path | None = None) -> sqlite3.Connection:
    path = resolve_db_path(db_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(str(path))
    conn.row_factory = sqlite3.Row
    return conn


def init_db(db_path: str | Path | None = None) -> Path:
    path = resolve_db_path(db_path)
    with get_connection(path) as conn:
        conn.execute(
            """
            CREATE TABLE IF NOT EXISTS drugs (
                id TEXT PRIMARY KEY,
                name TEXT NOT NULL,
                formulation TEXT NOT NULL,
                pathway TEXT NOT NULL,
                reaction_order INTEGER NOT NULL,
                k_ref REAL NOT NULL,
                t_ref_c REAL NOT NULL,
                ea_kj_mol REAL NOT NULL,
                rh_ref REAL NOT NULL,
                b_rh REAL NOT NULL,
                ph_opt REAL NOT NULL,
                alpha_ph REAL NOT NULL,
                spec_limit_pct REAL NOT NULL,
                default_temp_c REAL NOT NULL,
                default_rh REAL NOT NULL,
                default_ph REAL NOT NULL,
                notes TEXT NOT NULL
            )
            """
        )
        conn.execute(
            """
            CREATE TABLE IF NOT EXISTS scenarios (
                id INTEGER PRIMARY KEY AUTOINCREMENT,
                name TEXT NOT NULL,
                drug_ids_json TEXT NOT NULL,
                spec_json TEXT NOT NULL,
                created_at TEXT NOT NULL
            )
            """
        )
        count = conn.execute("SELECT COUNT(*) FROM drugs").fetchone()[0]
        if count == 0:
            conn.executemany(
                """
                INSERT INTO drugs (
                    id, name, formulation, pathway, reaction_order,
                    k_ref, t_ref_c, ea_kj_mol, rh_ref, b_rh,
                    ph_opt, alpha_ph, spec_limit_pct,
                    default_temp_c, default_rh, default_ph, notes
                ) VALUES (
                    :id, :name, :formulation, :pathway, :reaction_order,
                    :k_ref, :t_ref_c, :ea_kj_mol, :rh_ref, :b_rh,
                    :ph_opt, :alpha_ph, :spec_limit_pct,
                    :default_temp_c, :default_rh, :default_ph, :notes
                )
                """,
                SEED_DRUGS,
            )
            conn.commit()
    return path


def list_drugs(
    db_path: str | Path | None = None,
    search: str | None = None,
    pathway: str | None = None,
) -> list[dict[str, Any]]:
    init_db(db_path)
    clauses: list[str] = []
    params: list[Any] = []
    if search:
        like = f"%{search.strip()}%"
        clauses.append("(id LIKE ? OR name LIKE ? OR formulation LIKE ? OR notes LIKE ?)")
        params.extend([like, like, like, like])
    if pathway:
        clauses.append("pathway LIKE ?")
        params.append(f"%{pathway.strip()}%")
    where = f"WHERE {' AND '.join(clauses)}" if clauses else ""
    with get_connection(db_path) as conn:
        rows = conn.execute(f"SELECT * FROM drugs {where} ORDER BY name", params).fetchall()
    return [dict(r) for r in rows]


def get_drug(db_path: str | Path | None, drug_id_or_name: str) -> dict[str, Any] | None:
    init_db(db_path)
    key = drug_id_or_name.strip().lower()
    with get_connection(db_path) as conn:
        row = conn.execute(
            "SELECT * FROM drugs WHERE LOWER(id) = ? OR LOWER(name) = ?",
            (key, key),
        ).fetchone()
        if row:
            return dict(row)
        row = conn.execute(
            "SELECT * FROM drugs WHERE LOWER(id) LIKE ? OR LOWER(name) LIKE ? ORDER BY LENGTH(name) LIMIT 1",
            (f"%{key}%", f"%{key}%"),
        ).fetchone()
        return dict(row) if row else None


def query_readonly_sql(db_path: str | Path | None, sql: str, limit: int = 50) -> list[dict[str, Any]]:
    """Execute a read-only SELECT query against the SQLite database."""
    path = init_db(db_path)
    cleaned = sql.strip().rstrip(";")
    if not cleaned.lower().startswith(("select", "with")):
        raise ValueError("Only read-only SELECT / WITH queries are permitted.")
    uri = f"file:{path}?mode=ro"
    conn = sqlite3.connect(uri, uri=True)
    conn.row_factory = sqlite3.Row
    try:
        cur = conn.execute(cleaned)
        rows = cur.fetchmany(limit)
        return [dict(r) for r in rows]
    finally:
        conn.close()


def save_scenario(
    db_path: str | Path | None,
    name: str,
    drug_ids: list[str],
    spec: dict[str, Any],
) -> dict[str, Any]:
    init_db(db_path)
    now = datetime.now(timezone.utc).isoformat()
    with get_connection(db_path) as conn:
        cur = conn.execute(
            "INSERT INTO scenarios (name, drug_ids_json, spec_json, created_at) VALUES (?, ?, ?, ?)",
            (name.strip(), json.dumps(drug_ids), json.dumps(spec), now),
        )
        conn.commit()
        scenario_id = cur.lastrowid
    return {
        "id": scenario_id,
        "name": name.strip(),
        "drug_ids": drug_ids,
        "spec": spec,
        "created_at": now,
    }


def list_scenarios(db_path: str | Path | None = None) -> list[dict[str, Any]]:
    init_db(db_path)
    with get_connection(db_path) as conn:
        rows = conn.execute(
            "SELECT id, name, drug_ids_json, spec_json, created_at FROM scenarios ORDER BY id DESC LIMIT 30"
        ).fetchall()
    return [
        {
            "id": r["id"],
            "name": r["name"],
            "drug_ids": json.loads(r["drug_ids_json"]),
            "spec": json.loads(r["spec_json"]),
            "created_at": r["created_at"],
        }
        for r in rows
    ]


def delete_scenario(db_path: str | Path | None, scenario_id: int) -> bool:
    init_db(db_path)
    with get_connection(db_path) as conn:
        cur = conn.execute("DELETE FROM scenarios WHERE id = ?", (scenario_id,))
        conn.commit()
        return cur.rowcount > 0

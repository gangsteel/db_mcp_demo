"""End-to-end tests for the pure-Python Drug Stability What-If MCP Server & MCP App."""

from __future__ import annotations

import asyncio
from pathlib import Path

import pytest

import server
from db import init_db, list_drugs, query_readonly_sql
from engine import compute_what_if, safe_eval_expression


@pytest.fixture()
def tmp_db(tmp_path: Path) -> Path:
    db_path = tmp_path / "test_drugs.db"
    init_db(db_path)
    server._DB_PATH = db_path
    return db_path


def test_db_seed_and_readonly_query(tmp_db: Path) -> None:
    drugs = list_drugs(tmp_db)
    assert len(drugs) >= 7
    assert any(d["id"] == "aspirin" for d in drugs)

    rows = query_readonly_sql(tmp_db, "SELECT id, ea_kj_mol FROM drugs ORDER BY ea_kj_mol DESC LIMIT 3")
    assert len(rows) == 3
    assert rows[0]["ea_kj_mol"] >= rows[1]["ea_kj_mol"]

    with pytest.raises(ValueError):
        query_readonly_sql(tmp_db, "DELETE FROM drugs")


def test_safe_formula_evaluator() -> None:
    val = safe_eval_expression("t90_months * safety_margin", {"t90_months": 24.0, "safety_margin": 0.85})
    assert pytest.approx(val, rel=1e-6) == 20.4

    with pytest.raises(ValueError):
        safe_eval_expression("__import__('os').system('echo nope')", {})


def test_what_if_modes_and_custom_formula(tmp_db: Path) -> None:
    # 1. Degradation curve with custom formula
    res = compute_what_if(
        tmp_db,
        {
            "drug_ids": ["aspirin"],
            "view_mode": "degradation_curve",
            "controls": [
                {"name": "temp_c", "label": "Temp", "min": 5, "max": 50, "step": 1, "value": 35, "unit": "°C"},
                {"name": "rh", "label": "RH", "min": 20, "max": 85, "step": 1, "value": 75, "unit": "%"},
                {"name": "safety_factor", "label": "Safety Factor", "min": 0.5, "max": 1.0, "step": 0.05, "value": 0.8, "unit": "x"},
            ],
            "custom_formula": "t90_months * safety_factor",
            "custom_formula_label": "Conservative Shelf Life",
            "custom_formula_unit": "mo",
        },
    )
    assert res["spec"]["view_mode"] == "degradation_curve"
    assert len(res["chart"]["series"]) == 2  # baseline + what-if
    assert any(k["label"] == "Conservative Shelf Life" for k in res["kpis"])

    # 2. Thermal excursion mode
    exc = compute_what_if(
        tmp_db,
        {
            "drug_ids": ["insulin_glargine"],
            "view_mode": "excursion",
            "controls": [
                {"name": "temp_c", "label": "Storage Temp", "min": 2, "max": 15, "step": 0.5, "value": 5, "unit": "°C"},
                {"name": "excursion_temp_c", "label": "Spike Temp", "min": 15, "max": 60, "step": 1, "value": 40, "unit": "°C"},
                {"name": "excursion_hours", "label": "Spike Hours", "min": 0, "max": 168, "step": 2, "value": 48, "unit": "hrs"},
            ],
        },
    )
    assert len(exc["chart"]["series"]) == 2
    assert any("Excursion" in k["label"] or "Spike" in k["label"] for k in exc["kpis"])

    # 3. Parameter sweep across multiple drugs
    sweep = compute_what_if(
        tmp_db,
        {
            "drug_ids": ["aspirin", "ibuprofen"],
            "view_mode": "parameter_sweep",
            "sweep_param": "temp_c",
            "sweep_min": 5,
            "sweep_max": 45,
            "sweep_metric": "t90_months",
        },
    )
    assert len(sweep["chart"]["series"]) == 2
    assert len(sweep["chart"]["series"][0]["points"]) >= 11

    # 4. Horizon slider control & 'id' fallback
    short_h = compute_what_if(
        tmp_db,
        {
            "drug_ids": ["aspirin"],
            "view_mode": "degradation_curve",
            "controls": [
                {"id": "ph", "label": "pH", "min": 1, "max": 10, "step": 0.1, "value": 2.5, "unit": "pH"},
                {"name": "horizon_days", "label": "End Time", "min": 30, "max": 1825, "step": 30, "value": 60, "unit": "days"},
            ],
        },
    )
    assert short_h["chart"]["x_unit"] == "d"
    assert pytest.approx(short_h["chart"]["series"][0]["points"][-1]["x"], abs=0.1) == 60.0

    long_h = compute_what_if(
        tmp_db,
        {
            "drug_ids": ["aspirin"],
            "view_mode": "degradation_curve",
            "controls": [
                {"name": "horizon_days", "label": "End Time", "min": 30, "max": 1825, "step": 30, "value": 365.25, "unit": "days"},
            ],
        },
    )
    assert long_h["chart"]["x_unit"] == "mo"
    assert pytest.approx(long_h["chart"]["series"][0]["points"][-1]["x"], abs=0.1) == 12.0


def test_mcp_server_tools_and_ui_resource(tmp_db: Path) -> None:
    tools = asyncio.run(server.mcp.list_tools())
    by_name = {t.name: t for t in tools}

    assert "create_what_if_app" in by_name
    assert by_name["create_what_if_app"].meta == {"ui": {"resourceUri": server.APP_URI}}

    for app_tool in ("app_recalculate", "app_save_scenario", "app_list_scenarios", "app_delete_scenario"):
        assert by_name[app_tool].meta == {"ui": {"visibility": ["app"]}}

    resources = asyncio.run(server.mcp.list_resources())
    assert len(resources) == 1
    assert str(resources[0].uri) == server.APP_URI
    assert resources[0].mime_type == "text/html;profile=mcp-app"

    html = server.build_ui_html()
    assert len(html.encode("utf-8")) < 10 * 1024 * 1024
    assert "const __MCP_APPS__ =" in html
    assert "/*__MCP_APPS_SDK__*/" not in html
    assert "applyHostStyleVariables" in html

    # Invoke tool end-to-end
    call_res = asyncio.run(
        server.mcp.call_tool("create_what_if_app", {"drug_ids": ["aspirin"], "view_mode": "degradation_curve"})
    )
    assert call_res.structured_content is not None
    assert call_res.structured_content["drugs"][0]["id"] == "aspirin"

    # Save and list scenario via app-only tools
    save_res = asyncio.run(
        server.mcp.call_tool(
            "app_save_scenario",
            {"name": "Hot warehouse", "spec": call_res.structured_content["spec"]},
        )
    )
    assert len(save_res.structured_content["scenarios"]) == 1
    assert save_res.structured_content["scenarios"][0]["name"] == "Hot warehouse"

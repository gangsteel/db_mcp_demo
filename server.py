"""Pure-Python MCP server with real-time dynamic MCP App UI for drug degradation what-if analysis."""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path
from typing import Any, Literal

from mcp import types
from mcp.server.mcpserver import MCPServer

from db import (
    delete_scenario,
    init_db,
    list_drugs as db_list_drugs,
    list_scenarios,
    query_readonly_sql,
    resolve_db_path,
    save_scenario,
)
from engine import compute_what_if

ROOT_DIR = Path(__file__).resolve().parent
UI_HTML_PATH = ROOT_DIR / "ui" / "app.html"
SDK_BUNDLE_PATH = ROOT_DIR / "ui" / "vendor" / "ext-apps.mjs"

APP_URI = "ui://drug-stability/what-if.html"
APP_MIME_TYPE = "text/html;profile=mcp-app"

INLINE_UI_META: dict[str, Any] = {"ui": {"resourceUri": APP_URI}}
APP_ONLY_META: dict[str, Any] = {"ui": {"visibility": ["app"]}}

_DB_PATH: Path = resolve_db_path()


def _transform_esm_for_inline(esm_source: str) -> str:
    """Convert the vendored standalone ESM bundle into an inline-safe const object."""
    cleaned = re.sub(r"//# sourceMappingURL=.*$", "", esm_source, flags=re.MULTILINE)
    # Match the last `export{...};` emitted by esbuild (license comments may follow)
    matches = list(re.finditer(r"export\s*\{([^}]+)\}\s*;", cleaned, flags=re.DOTALL))
    if not matches:
        raise RuntimeError("Could not locate export block in vendored ext-apps.mjs bundle.")
    match = matches[-1]

    export_items = [item.strip() for item in match.group(1).split(",") if item.strip()]
    pairs: list[str] = []
    for item in export_items:
        if " as " in item:
            local_name, exported_name = [p.strip() for p in item.split(" as ", 1)]
            pairs.append(f"{exported_name}: {local_name}")
        else:
            pairs.append(f"{item}: {item}")

    replacement = "const __MCP_APPS__ = {" + ", ".join(pairs) + "};"
    transformed = cleaned[: match.start()] + replacement + cleaned[match.end() :]
    # Prevent accidental closing of inline <script> tag
    return transformed.replace("</script", "<\\/script")


def build_ui_html() -> str:
    """Assemble the single-file, zero-external-dependency MCP App HTML document."""
    html_template = UI_HTML_PATH.read_text(encoding="utf-8")
    sdk_source = _transform_esm_for_inline(SDK_BUNDLE_PATH.read_text(encoding="utf-8"))
    placeholder = "/*__MCP_APPS_SDK__*/"
    if placeholder not in html_template:
        raise RuntimeError(f"Placeholder {placeholder} not found in {UI_HTML_PATH}")
    return html_template.replace(placeholder, sdk_source, 1)


mcp = MCPServer(
    name="drug-stability-what-if",
    title="Drug Stability What-If Workbench",
    instructions=(
        "A database-backed pharmaceutical stability server with a real-time dynamic MCP App UI. "
        "First inspect available drugs with `list_drugs` or `query_drug_database`, then call "
        "`create_what_if_app` with a tailored UI specification (mode, drugs, controls, presets, "
        "and optional custom_formula) to render an interactive what-if analysis UI directly in chat. "
        "When the user refines their question, call `create_what_if_app` again with the updated spec "
        "so the UI adapts in real time."
    ),
)


@mcp.resource(
    APP_URI,
    name="Drug Stability What-If App",
    description="Interactive real-time what-if workbench for pharmaceutical degradation kinetics.",
    mime_type=APP_MIME_TYPE,
    meta={"ui": {"prefersBorder": False}},
)
def what_if_app_html() -> str:
    return build_ui_html()


@mcp.tool(
    title="List Drugs in Database",
    description=(
        "Query the SQLite pharmaceutical stability database to inspect available drugs and their "
        "Arrhenius kinetic parameters (k_ref, Ea, humidity sensitivity B, optimal pH, reaction order, spec limit)."
    ),
)
def list_drugs(
    search: str | None = None,
    pathway: str | None = None,
) -> types.CallToolResult:
    drugs = db_list_drugs(_DB_PATH, search=search, pathway=pathway)
    if not drugs:
        text = "No matching drugs found in the database."
    else:
        lines = [f"Found {len(drugs)} drug(s) in SQLite database:"]
        for d in drugs:
            lines.append(
                f"- `{d['id']}` — **{d['name']}** ({d['formulation']}): "
                f"order={d['reaction_order']}, k_ref={d['k_ref']}/day @ {d['t_ref_c']}°C, "
                f"Ea={d['ea_kj_mol']} kJ/mol, B_RH={d['b_rh']}, pH_opt={d['ph_opt']} (α={d['alpha_ph']}), "
                f"spec={d['spec_limit_pct']}%"
            )
        text = "\n".join(lines)
    return types.CallToolResult(
        content=[types.TextContent(type="text", text=text)],
        structured_content={"drugs": drugs},
    )


@mcp.tool(
    title="Query Drug Database (Read-Only SQL)",
    description=(
        "Run a read-only SQLite SELECT query against the `drugs` or `scenarios` tables to filter, "
        "rank, or aggregate stored drug degradation parameters."
    ),
)
def query_drug_database(sql: str) -> types.CallToolResult:
    rows = query_readonly_sql(_DB_PATH, sql)
    text = json.dumps(rows, indent=2) if rows else "Query returned 0 rows."
    return types.CallToolResult(
        content=[types.TextContent(type="text", text=text)],
        structured_content={"rows": rows, "row_count": len(rows)},
    )


@mcp.tool(
    title="Create Real-Time What-If Analysis UI",
    description=(
        "Compute drug degradation kinetics from the SQLite database and render a real-time, "
        "dynamically tailored interactive What-If UI in the chat. Customize `view_mode`, `drug_ids`, "
        "`controls` (list of dicts with `name`, `label`, `min`, `max`, `step`, `value`, `unit`; "
        "built-in control names: `temp_c`, `rh`, `ph`, `spec_limit_pct`, `horizon_days`, "
        "`horizon_months`, `excursion_temp_c`, `excursion_hours`, `excursion_start_day`, plus any "
        "custom variable referenced in `custom_formula`), `presets`, sweep ranges, or "
        "`custom_formula` to match the user's exact request."
    ),
    meta=INLINE_UI_META,
)
def create_what_if_app(
    drug_ids: list[str] | None = None,
    title: str | None = None,
    description: str | None = None,
    view_mode: Literal["degradation_curve", "parameter_sweep", "comparison", "excursion"] | None = None,
    controls: list[dict[str, Any]] | None = None,
    presets: list[dict[str, Any]] | None = None,
    sweep_param: str | None = None,
    sweep_min: float | None = None,
    sweep_max: float | None = None,
    sweep_steps: int | None = None,
    sweep_metric: Literal["t90_months", "t90_days", "k", "custom"] | None = None,
    horizon_days: float | None = None,
    custom_formula: str | None = None,
    custom_formula_label: str | None = None,
    custom_formula_unit: str | None = None,
) -> types.CallToolResult:
    spec: dict[str, Any] = {
        "drug_ids": drug_ids,
        "title": title,
        "description": description,
        "view_mode": view_mode,
        "controls": controls,
        "presets": presets,
        "sweep_param": sweep_param,
        "sweep_min": sweep_min,
        "sweep_max": sweep_max,
        "sweep_steps": sweep_steps,
        "sweep_metric": sweep_metric,
        "horizon_days": horizon_days,
        "custom_formula": custom_formula,
        "custom_formula_label": custom_formula_label,
        "custom_formula_unit": custom_formula_unit,
    }
    # Strip None keys so engine applies clean defaults
    clean_spec = {k: v for k, v in spec.items() if v is not None}
    result = compute_what_if(_DB_PATH, clean_spec)
    result["scenarios"] = list_scenarios(_DB_PATH)
    return types.CallToolResult(
        content=[types.TextContent(type="text", text=result["summary_text"])],
        structured_content=result,
    )


@mcp.tool(
    title="Recalculate What-If State",
    description="App-only tool invoked by the interactive UI when sliders, drugs, or view modes change.",
    meta=APP_ONLY_META,
)
def app_recalculate(spec: dict[str, Any]) -> types.CallToolResult:
    result = compute_what_if(_DB_PATH, spec)
    result["scenarios"] = list_scenarios(_DB_PATH)
    return types.CallToolResult(
        content=[types.TextContent(type="text", text=result["summary_text"])],
        structured_content=result,
    )


@mcp.tool(
    title="Save What-If Scenario",
    description="App-only tool to persist a named what-if scenario in SQLite.",
    meta=APP_ONLY_META,
)
def app_save_scenario(name: str, spec: dict[str, Any]) -> types.CallToolResult:
    drug_ids = spec.get("drug_ids") or []
    saved = save_scenario(_DB_PATH, name=name, drug_ids=drug_ids, spec=spec)
    scenarios = list_scenarios(_DB_PATH)
    return types.CallToolResult(
        content=[types.TextContent(type="text", text=f"Saved scenario '{saved['name']}'.")],
        structured_content={"saved": saved, "scenarios": scenarios},
    )


@mcp.tool(
    title="List Saved Scenarios",
    description="App-only tool to fetch persisted what-if scenarios from SQLite.",
    meta=APP_ONLY_META,
)
def app_list_scenarios() -> types.CallToolResult:
    scenarios = list_scenarios(_DB_PATH)
    return types.CallToolResult(
        content=[types.TextContent(type="text", text=f"{len(scenarios)} saved scenario(s).")],
        structured_content={"scenarios": scenarios},
    )


@mcp.tool(
    title="Delete Saved Scenario",
    description="App-only tool to delete a persisted scenario by ID.",
    meta=APP_ONLY_META,
)
def app_delete_scenario(scenario_id: int) -> types.CallToolResult:
    deleted = delete_scenario(_DB_PATH, scenario_id)
    scenarios = list_scenarios(_DB_PATH)
    return types.CallToolResult(
        content=[types.TextContent(type="text", text=f"Deleted scenario {scenario_id}: {deleted}")],
        structured_content={"deleted": deleted, "scenarios": scenarios},
    )


def main() -> None:
    global _DB_PATH
    parser = argparse.ArgumentParser(description="Drug Stability What-If MCP Server")
    parser.add_argument(
        "--transport",
        choices=["stdio", "streamable-http", "sse"],
        default="stdio",
        help="MCP transport to run (default: stdio)",
    )
    parser.add_argument("--db", default=None, help="Path to SQLite database file")
    args = parser.parse_args()

    _DB_PATH = resolve_db_path(args.db)
    init_db(_DB_PATH)
    mcp.run(transport=args.transport)


if __name__ == "__main__":
    main()

"""Drug degradation kinetics engine, parameter sweep/excursion modeling, and safe custom formula evaluator."""

from __future__ import annotations

import ast
import math
from pathlib import Path
from typing import Any

from db import get_drug, list_drugs

R_KJ_MOL_K = 0.008314462618
DAYS_PER_MONTH = 30.4375

ICH_PRESETS: list[dict[str, Any]] = [
    {"id": "refrigerated", "label": "Refrigerated (5 °C)", "values": {"temp_c": 5.0, "rh": 50.0}},
    {"id": "ich_zone_ii", "label": "ICH Zone II (25 °C / 60% RH)", "values": {"temp_c": 25.0, "rh": 60.0}},
    {"id": "ich_zone_ivb", "label": "ICH Zone IVb (30 °C / 75% RH)", "values": {"temp_c": 30.0, "rh": 75.0}},
    {"id": "accelerated", "label": "Accelerated (40 °C / 75% RH)", "values": {"temp_c": 40.0, "rh": 75.0}},
]

SERIES_COLORS = [
    "#2563eb",  # blue
    "#16a34a",  # green
    "#d97706",  # amber
    "#dc2626",  # red
    "#7c3aed",  # violet
    "#0891b2",  # cyan
]

_SAFE_FUNCS: dict[str, Any] = {
    "exp": math.exp,
    "log": math.log,
    "ln": math.log,
    "log10": math.log10,
    "sqrt": math.sqrt,
    "abs": abs,
    "min": min,
    "max": max,
    "pow": pow,
    "round": round,
}


def safe_eval_expression(expression: str, variables: dict[str, float]) -> float:
    """Safely evaluate a mathematical expression using an AST whitelist."""
    tree = ast.parse(expression, mode="eval")

    def _eval(node: ast.AST) -> float:
        if isinstance(node, ast.Expression):
            return _eval(node.body)
        if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
            return float(node.value)
        if isinstance(node, ast.Name):
            if node.id in variables:
                return float(variables[node.id])
            if node.id == "e":
                return math.e
            if node.id == "pi":
                return math.pi
            raise ValueError(f"Unknown variable '{node.id}' in expression.")
        if isinstance(node, ast.UnaryOp):
            val = _eval(node.operand)
            if isinstance(node.op, ast.UAdd):
                return +val
            if isinstance(node.op, ast.USub):
                return -val
            raise ValueError(f"Unsupported unary operator: {type(node.op).__name__}")
        if isinstance(node, ast.BinOp):
            left = _eval(node.left)
            right = _eval(node.right)
            if isinstance(node.op, ast.Add):
                return left + right
            if isinstance(node.op, ast.Sub):
                return left - right
            if isinstance(node.op, ast.Mult):
                return left * right
            if isinstance(node.op, ast.Div):
                return left / right if right != 0 else float("inf")
            if isinstance(node.op, ast.Pow):
                if abs(right) > 100:
                    raise ValueError("Exponent magnitude limited to 100.")
                return left**right
            raise ValueError(f"Unsupported binary operator: {type(node.op).__name__}")
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            fn = _SAFE_FUNCS.get(node.func.id)
            if fn is None:
                raise ValueError(f"Unsupported function '{node.func.id}'.")
            args = [_eval(a) for a in node.args]
            return float(fn(*args))
        if isinstance(node, ast.IfExp):
            cond = _eval_bool(node.test)
            return _eval(node.body) if cond else _eval(node.orelse)
        raise ValueError(f"Unsupported syntax element: {type(node).__name__}")

    def _eval_bool(node: ast.AST) -> bool:
        if isinstance(node, ast.Compare) and len(node.ops) == 1 and len(node.comparators) == 1:
            left = _eval(node.left)
            right = _eval(node.comparators[0])
            op = node.ops[0]
            if isinstance(op, ast.Lt):
                return left < right
            if isinstance(op, ast.LtE):
                return left <= right
            if isinstance(op, ast.Gt):
                return left > right
            if isinstance(op, ast.GtE):
                return left >= right
            if isinstance(op, ast.Eq):
                return left == right
            if isinstance(op, ast.NotEq):
                return left != right
        raise ValueError("Unsupported conditional expression.")

    result = _eval(tree)
    if math.isnan(result) or math.isinf(result):
        raise ValueError("Expression evaluated to NaN or infinity.")
    return result


def compute_rate_constant(
    drug: dict[str, Any],
    temp_c: float,
    rh: float,
    ph: float,
) -> dict[str, float]:
    """Compute modified Arrhenius rate constant k(T, RH, pH) and factor contributions."""
    t_k = temp_c + 273.15
    t_ref_k = drug["t_ref_c"] + 273.15

    ea = drug["ea_kj_mol"]
    temp_exponent = -(ea / R_KJ_MOL_K) * ((1.0 / t_k) - (1.0 / t_ref_k))
    rh_exponent = drug["b_rh"] * (rh - drug["rh_ref"])
    ph_exponent = drug["alpha_ph"] * abs(ph - drug["ph_opt"])

    # Clamp exponent to avoid overflow on extreme user inputs
    temp_factor = math.exp(max(-30.0, min(30.0, temp_exponent)))
    rh_factor = math.exp(max(-20.0, min(20.0, rh_exponent)))
    ph_factor = math.exp(max(-20.0, min(20.0, ph_exponent)))

    k = drug["k_ref"] * temp_factor * rh_factor * ph_factor

    # Baseline rate constant at drug's default label storage
    base_t_k = drug["default_temp_c"] + 273.15
    base_temp_exp = -(ea / R_KJ_MOL_K) * ((1.0 / base_t_k) - (1.0 / t_ref_k))
    base_rh_exp = drug["b_rh"] * (drug["default_rh"] - drug["rh_ref"])
    base_ph_exp = drug["alpha_ph"] * abs(drug["default_ph"] - drug["ph_opt"])
    k_base = drug["k_ref"] * math.exp(base_temp_exp + base_rh_exp + base_ph_exp)

    return {
        "k": k,
        "k_baseline": k_base,
        "temp_factor": temp_factor,
        "rh_factor": rh_factor,
        "ph_factor": ph_factor,
        "acceleration_vs_baseline": k / k_base if k_base > 0 else 1.0,
    }


def potency_at_time(c0: float, k: float, t_days: float, order: int) -> float:
    if t_days <= 0 or k <= 0:
        return c0
    if order == 0:
        return max(0.0, c0 - k * t_days)
    if order == 1:
        return c0 * math.exp(-k * t_days)
    # 2nd order
    return c0 / (1.0 + c0 * k * t_days)


def time_to_potency(c0: float, target_c: float, k: float, order: int) -> float:
    if target_c >= c0:
        return 0.0
    if k <= 0:
        return float("inf")
    if order == 0:
        return (c0 - target_c) / k
    if order == 1:
        return math.log(c0 / target_c) / k
    # 2nd order
    return (1.0 / target_c - 1.0 / c0) / k


def simulate_excursion(
    drug: dict[str, Any],
    temp_c: float,
    rh: float,
    ph: float,
    spec_limit_pct: float,
    excursion_temp_c: float,
    excursion_hours: float,
    excursion_start_day: float = 0.0,
    c0: float = 100.0,
) -> dict[str, Any]:
    """Simulate a temporary thermal excursion and compute remaining shelf life."""
    order = int(drug["reaction_order"])
    base_rates = compute_rate_constant(drug, temp_c, rh, ph)
    exc_rates = compute_rate_constant(drug, excursion_temp_c, rh, ph)

    k_norm = base_rates["k"]
    k_exc = exc_rates["k"]
    t90_no_exc = time_to_potency(c0, spec_limit_pct, k_norm, order)

    exc_days = max(0.0, excursion_hours / 24.0)
    if exc_days <= 0:
        return {
            "t90_no_excursion_days": t90_no_exc,
            "t90_with_excursion_days": t90_no_exc,
            "shelf_life_lost_days": 0.0,
            "potency_lost_during_excursion_pct": 0.0,
            "k_norm": k_norm,
            "k_exc": k_exc,
        }

    start_day = max(0.0, excursion_start_day)
    c_before = potency_at_time(c0, k_norm, start_day, order)
    c_after = potency_at_time(c_before, k_exc, exc_days, order)
    potency_drop = max(0.0, c_before - c_after)

    if c_before <= spec_limit_pct:
        t90_with_exc = t90_no_exc
    elif c_after <= spec_limit_pct:
        t90_with_exc = start_day + time_to_potency(c_before, spec_limit_pct, k_exc, order)
    else:
        t90_with_exc = start_day + exc_days + time_to_potency(c_after, spec_limit_pct, k_norm, order)

    return {
        "t90_no_excursion_days": t90_no_exc,
        "t90_with_excursion_days": t90_with_exc,
        "shelf_life_lost_days": max(0.0, t90_no_exc - t90_with_exc),
        "potency_lost_during_excursion_pct": potency_drop,
        "k_norm": k_norm,
        "k_exc": k_exc,
        "c_before": c_before,
        "c_after": c_after,
    }


def default_controls_for_mode(drug: dict[str, Any], view_mode: str) -> list[dict[str, Any]]:
    """Build sensible default real-time controls for a given drug and view mode."""
    controls: list[dict[str, Any]] = [
        {
            "name": "temp_c",
            "label": "Storage Temperature",
            "type": "slider",
            "min": 2.0,
            "max": 60.0,
            "step": 0.5,
            "value": drug["default_temp_c"],
            "unit": "°C",
        },
        {
            "name": "rh",
            "label": "Relative Humidity",
            "type": "slider",
            "min": 10.0,
            "max": 90.0,
            "step": 1.0,
            "value": drug["default_rh"],
            "unit": "% RH",
        },
        {
            "name": "ph",
            "label": "Formulation pH",
            "type": "slider",
            "min": 1.5,
            "max": 10.0,
            "step": 0.1,
            "value": drug["default_ph"],
            "unit": "pH",
        },
        {
            "name": "spec_limit_pct",
            "label": "Potency Spec Limit",
            "type": "slider",
            "min": 80.0,
            "max": 98.0,
            "step": 0.5,
            "value": drug["spec_limit_pct"],
            "unit": "%",
        },
    ]
    if view_mode == "excursion":
        controls.extend(
            [
                {
                    "name": "excursion_temp_c",
                    "label": "Excursion Spike Temp",
                    "type": "slider",
                    "min": 15.0,
                    "max": 70.0,
                    "step": 1.0,
                    "value": 40.0,
                    "unit": "°C",
                },
                {
                    "name": "excursion_hours",
                    "label": "Excursion Duration",
                    "type": "slider",
                    "min": 0.0,
                    "max": 240.0,
                    "step": 2.0,
                    "value": 48.0,
                    "unit": "hrs",
                },
            ]
        )
    return controls


def _format_duration(days: float) -> tuple[str, str]:
    if math.isinf(days) or days > 36500:
        return (">100", "yrs")
    if days < 60:
        return (f"{days:.1f}", "days")
    months = days / DAYS_PER_MONTH
    if months < 48:
        return (f"{months:.1f}", "months")
    return (f"{days / 365.25:.1f}", "years")


def _extract_control_values(controls: list[dict[str, Any]]) -> dict[str, float]:
    values: dict[str, float] = {}
    for c in controls:
        name = c["name"]
        val = c.get("value", c.get("default", 0.0))
        values[name] = float(val) if not isinstance(val, bool) else (1.0 if val else 0.0)
    return values


def _eval_custom_metric(
    formula: str | None,
    drug: dict[str, Any],
    rates: dict[str, float],
    t90_days: float,
    t50_days: float,
    ctrl_vals: dict[str, float],
) -> float | None:
    if not formula:
        return None
    env: dict[str, float] = {
        "k_ref": float(drug["k_ref"]),
        "t_ref_c": float(drug["t_ref_c"]),
        "ea_kj_mol": float(drug["ea_kj_mol"]),
        "rh_ref": float(drug["rh_ref"]),
        "b_rh": float(drug["b_rh"]),
        "ph_opt": float(drug["ph_opt"]),
        "alpha_ph": float(drug["alpha_ph"]),
        "spec_limit_pct": float(ctrl_vals.get("spec_limit_pct", drug["spec_limit_pct"])),
        "k": rates["k"],
        "k_baseline": rates["k_baseline"],
        "acceleration": rates["acceleration_vs_baseline"],
        "t90_days": t90_days,
        "t90_months": t90_days / DAYS_PER_MONTH,
        "t50_days": t50_days,
        "t50_months": t50_days / DAYS_PER_MONTH,
    }
    env.update(ctrl_vals)
    return safe_eval_expression(formula, env)


def compute_what_if(db_path: str | Path | None, spec: dict[str, Any]) -> dict[str, Any]:
    """Compute dynamic what-if analysis payload for the MCP App UI and LLM summary."""
    all_drugs = list_drugs(db_path)
    if not all_drugs:
        raise ValueError("No drugs found in database.")

    requested_ids = spec.get("drug_ids") or []
    if isinstance(requested_ids, str):
        requested_ids = [requested_ids]

    selected_drugs: list[dict[str, Any]] = []
    for key in requested_ids:
        found = get_drug(db_path, key)
        if found and found["id"] not in {d["id"] for d in selected_drugs}:
            selected_drugs.append(found)
    if not selected_drugs:
        selected_drugs = [all_drugs[0]]

    primary = selected_drugs[0]
    view_mode = spec.get("view_mode") or (
        "comparison" if len(selected_drugs) > 1 else "degradation_curve"
    )
    if view_mode not in {"degradation_curve", "parameter_sweep", "comparison", "excursion"}:
        view_mode = "degradation_curve"

    raw_controls = spec.get("controls")
    if not raw_controls:
        controls = default_controls_for_mode(primary, view_mode)
    else:
        controls = []
        for c in raw_controls:
            ctrl_name = str(c.get("name") or c.get("id") or "")
            if not ctrl_name:
                raise ValueError("Each control must specify a 'name' (or 'id').")
            controls.append(
                {
                    "name": ctrl_name,
                    "label": str(c.get("label", ctrl_name)),
                    "type": str(c.get("type", "slider")),
                    "min": float(c.get("min", 0.0)),
                    "max": float(c.get("max", 100.0)),
                    "step": float(c.get("step", 1.0)),
                    "value": float(c.get("value", c.get("default", c.get("min", 0.0)))),
                    "unit": str(c.get("unit", "")),
                }
            )

    ctrl_vals = _extract_control_values(controls)
    temp_c = ctrl_vals.get("temp_c", primary["default_temp_c"])
    rh = ctrl_vals.get("rh", primary["default_rh"])
    ph = ctrl_vals.get("ph", primary["default_ph"])
    spec_limit = ctrl_vals.get("spec_limit_pct", primary["spec_limit_pct"])
    exc_temp_c = ctrl_vals.get("excursion_temp_c", 40.0)
    exc_hours = ctrl_vals.get("excursion_hours", 48.0 if view_mode == "excursion" else 0.0)
    exc_start_day = ctrl_vals.get("excursion_start_day", 0.0)

    custom_formula = spec.get("custom_formula") or None
    custom_label = spec.get("custom_formula_label") or "Custom Metric"
    custom_unit = spec.get("custom_formula_unit") or ""

    presets = spec.get("presets") if spec.get("presets") is not None else ICH_PRESETS

    rates = compute_rate_constant(primary, temp_c, rh, ph)
    order = int(primary["reaction_order"])
    t90_days = time_to_potency(100.0, spec_limit, rates["k"], order)
    t50_days = time_to_potency(100.0, 50.0, rates["k"], order)
    base_t90_days = time_to_potency(100.0, primary["spec_limit_pct"], rates["k_baseline"], order)

    custom_val: float | None = None
    custom_error: str | None = None
    if custom_formula:
        try:
            custom_val = _eval_custom_metric(custom_formula, primary, rates, t90_days, t50_days, ctrl_vals)
        except Exception as err:
            custom_error = str(err)

    kpis: list[dict[str, Any]] = []
    table_rows: list[dict[str, Any]] = []
    chart: dict[str, Any] = {}

    if view_mode == "parameter_sweep":
        sweep_param = spec.get("sweep_param") or "temp_c"
        sweep_min = float(spec.get("sweep_min", 5.0 if sweep_param == "temp_c" else 10.0))
        sweep_max = float(spec.get("sweep_max", 50.0 if sweep_param == "temp_c" else 90.0))
        sweep_steps = max(10, min(80, int(spec.get("sweep_steps", 40))))
        sweep_metric = spec.get("sweep_metric") or "t90_months"

        unit_map = {"temp_c": "°C", "rh": "% RH", "ph": "pH"}
        label_map = {"temp_c": "Temperature (°C)", "rh": "Relative Humidity (% RH)", "ph": "pH"}
        ctrl_match = next((c for c in controls if c["name"] == sweep_param), None)
        x_label = ctrl_match["label"] if ctrl_match else label_map.get(sweep_param, sweep_param)
        x_unit = ctrl_match["unit"] if ctrl_match else unit_map.get(sweep_param, "")

        y_label_map = {
            "t90_months": "Predicted Shelf Life (months)",
            "t90_days": "Predicted Shelf Life (days)",
            "k": "Rate Constant k (1/day)",
            "custom": f"{custom_label} ({custom_unit})".strip(),
        }
        y_unit_map = {"t90_months": "mo", "t90_days": "d", "k": "1/d", "custom": custom_unit}

        series: list[dict[str, Any]] = []
        for idx, drug in enumerate(selected_drugs):
            pts = []
            d_order = int(drug["reaction_order"])
            for i in range(sweep_steps + 1):
                x = sweep_min + (sweep_max - sweep_min) * (i / sweep_steps)
                local_vals = dict(ctrl_vals)
                local_vals[sweep_param] = x
                lt = local_vals.get("temp_c", drug["default_temp_c"])
                lrh = local_vals.get("rh", drug["default_rh"])
                lph = local_vals.get("ph", drug["default_ph"])
                lspec = local_vals.get("spec_limit_pct", drug["spec_limit_pct"])
                lr = compute_rate_constant(drug, lt, lrh, lph)
                lt90 = time_to_potency(100.0, lspec, lr["k"], d_order)
                lt50 = time_to_potency(100.0, 50.0, lr["k"], d_order)

                if sweep_metric == "t90_days":
                    y = min(lt90, 3650.0)
                elif sweep_metric == "k":
                    y = lr["k"]
                elif sweep_metric == "custom" and custom_formula:
                    y = _eval_custom_metric(custom_formula, drug, lr, lt90, lt50, local_vals) or 0.0
                else:
                    y = min(lt90 / DAYS_PER_MONTH, 120.0)
                pts.append({"x": round(x, 3), "y": round(y, 5)})

            cur_x = ctrl_vals.get(sweep_param, (sweep_min + sweep_max) / 2.0)
            cur_r = compute_rate_constant(drug, temp_c, rh, ph)
            cur_t90 = time_to_potency(100.0, spec_limit, cur_r["k"], d_order)
            cur_y = (
                cur_t90
                if sweep_metric == "t90_days"
                else cur_r["k"]
                if sweep_metric == "k"
                else (
                    _eval_custom_metric(custom_formula, drug, cur_r, cur_t90, t50_days, ctrl_vals)
                    if sweep_metric == "custom" and custom_formula
                    else min(cur_t90 / DAYS_PER_MONTH, 120.0)
                )
            )
            series.append(
                {
                    "id": drug["id"],
                    "label": drug["name"],
                    "color": SERIES_COLORS[idx % len(SERIES_COLORS)],
                    "dashed": False,
                    "points": pts,
                    "marker": {
                        "x": round(cur_x, 2),
                        "y": round(float(cur_y or 0.0), 4),
                        "label": f"{cur_x:.1f}{x_unit} → {float(cur_y or 0.0):.2f} {y_unit_map.get(sweep_metric, '')}",
                    },
                }
            )
            val_str, dur_unit = _format_duration(cur_t90)
            table_rows.append(
                {
                    "drug": drug["name"],
                    "k_day": f"{cur_r['k']:.2e}",
                    "t90": f"{val_str} {dur_unit}",
                    "accel": f"{cur_r['acceleration_vs_baseline']:.2f}x",
                }
            )

        chart = {
            "x_label": x_label,
            "y_label": y_label_map.get(sweep_metric, "Shelf Life (months)"),
            "x_unit": x_unit,
            "y_unit": y_unit_map.get(sweep_metric, "mo"),
            "threshold": None,
            "series": series,
        }
    else:
        # Degradation curve / comparison / excursion
        if "horizon_days" in ctrl_vals and ctrl_vals["horizon_days"] > 0:
            horizon_days = float(ctrl_vals["horizon_days"])
        elif "horizon_months" in ctrl_vals and ctrl_vals["horizon_months"] > 0:
            horizon_days = float(ctrl_vals["horizon_months"]) * DAYS_PER_MONTH
        elif "end_time_days" in ctrl_vals and ctrl_vals["end_time_days"] > 0:
            horizon_days = float(ctrl_vals["end_time_days"])
        elif "end_time_months" in ctrl_vals and ctrl_vals["end_time_months"] > 0:
            horizon_days = float(ctrl_vals["end_time_months"]) * DAYS_PER_MONTH
        elif spec.get("horizon_days"):
            horizon_days = float(spec["horizon_days"])
        else:
            ref_t90 = max(t90_days, base_t90_days) if view_mode != "comparison" else max(
                time_to_potency(
                    100.0,
                    spec_limit,
                    compute_rate_constant(d, temp_c, rh, ph)["k"],
                    int(d["reaction_order"]),
                )
                for d in selected_drugs
            )
            horizon_days = max(14.0, min(1825.0, ref_t90 * 1.25))

        use_months = horizon_days >= 90.0
        x_scale = DAYS_PER_MONTH if use_months else 1.0
        x_unit = "mo" if use_months else "d"
        x_label = "Time (months)" if use_months else "Time (days)"
        steps = 60

        series = []
        if view_mode == "excursion":
            exc_res = simulate_excursion(
                primary, temp_c, rh, ph, spec_limit, exc_temp_c, exc_hours, exc_start_day
            )
            exc_days = exc_hours / 24.0
            pts_norm = []
            pts_exc = []
            for i in range(steps + 1):
                t = horizon_days * (i / steps)
                pts_norm.append(
                    {"x": round(t / x_scale, 3), "y": round(potency_at_time(100.0, exc_res["k_norm"], t, order), 3)}
                )
                if t <= exc_start_day:
                    c_exc = potency_at_time(100.0, exc_res["k_norm"], t, order)
                elif t <= exc_start_day + exc_days:
                    c_before = potency_at_time(100.0, exc_res["k_norm"], exc_start_day, order)
                    c_exc = potency_at_time(c_before, exc_res["k_exc"], t - exc_start_day, order)
                else:
                    c_before = potency_at_time(100.0, exc_res["k_norm"], exc_start_day, order)
                    c_after = potency_at_time(c_before, exc_res["k_exc"], exc_days, order)
                    c_exc = potency_at_time(c_after, exc_res["k_norm"], t - exc_start_day - exc_days, order)
                pts_exc.append({"x": round(t / x_scale, 3), "y": round(c_exc, 3)})

            series.append(
                {
                    "id": "no_excursion",
                    "label": f"No Excursion ({temp_c:.1f} °C)",
                    "color": "#94a3b8",
                    "dashed": True,
                    "points": pts_norm,
                    "marker": {
                        "x": round(exc_res["t90_no_excursion_days"] / x_scale, 2),
                        "y": spec_limit,
                        "label": f"Normal t90: {_format_duration(exc_res['t90_no_excursion_days'])[0]} {_format_duration(exc_res['t90_no_excursion_days'])[1]}",
                    },
                }
            )
            series.append(
                {
                    "id": "with_excursion",
                    "label": f"+{exc_hours:.0f}h @ {exc_temp_c:.1f} °C",
                    "color": "#dc2626",
                    "dashed": False,
                    "points": pts_exc,
                    "marker": {
                        "x": round(exc_res["t90_with_excursion_days"] / x_scale, 2),
                        "y": spec_limit,
                        "label": f"Post-excursion t90: {_format_duration(exc_res['t90_with_excursion_days'])[0]} {_format_duration(exc_res['t90_with_excursion_days'])[1]}",
                    },
                }
            )
            lost_val, lost_unit = _format_duration(exc_res["shelf_life_lost_days"])
            rem_val, rem_unit = _format_duration(exc_res["t90_with_excursion_days"])
            kpis.extend(
                [
                    {
                        "label": "Post-Excursion Shelf Life",
                        "value": rem_val,
                        "unit": rem_unit,
                        "delta": f"-{lost_val} {lost_unit} lost",
                        "status": "danger" if exc_res["shelf_life_lost_days"] > 30 else "warning",
                    },
                    {
                        "label": "Potency Lost in Spike",
                        "value": f"{exc_res['potency_lost_during_excursion_pct']:.2f}",
                        "unit": "%",
                        "delta": f"{exc_hours:.0f}h @ {exc_temp_c:.1f} °C",
                        "status": "danger" if exc_res["potency_lost_during_excursion_pct"] > 2.0 else "info",
                    },
                ]
            )
            table_rows.append(
                {
                    "drug": primary["name"],
                    "k_day": f"{exc_res['k_exc']:.2e} (spike)",
                    "t90": f"{rem_val} {rem_unit}",
                    "accel": f"-{lost_val} {lost_unit}",
                }
            )
        else:
            # Single drug (with baseline overlay) or multi-drug comparison
            if len(selected_drugs) == 1:
                base_pts = [
                    {
                        "x": round((horizon_days * i / steps) / x_scale, 3),
                        "y": round(potency_at_time(100.0, rates["k_baseline"], horizon_days * i / steps, order), 3),
                    }
                    for i in range(steps + 1)
                ]
                b_val, b_unit = _format_duration(base_t90_days)
                series.append(
                    {
                        "id": "baseline",
                        "label": f"Label Baseline ({primary['default_temp_c']} °C / {primary['default_rh']}% RH)",
                        "color": "#94a3b8",
                        "dashed": True,
                        "points": base_pts,
                        "marker": {
                            "x": round(base_t90_days / x_scale, 2),
                            "y": primary["spec_limit_pct"],
                            "label": f"Baseline t90: {b_val} {b_unit}",
                        },
                    }
                )

            for idx, drug in enumerate(selected_drugs):
                dr = compute_rate_constant(drug, temp_c, rh, ph)
                d_order = int(drug["reaction_order"])
                dt90 = time_to_potency(100.0, spec_limit, dr["k"], d_order)
                pts = [
                    {
                        "x": round((horizon_days * i / steps) / x_scale, 3),
                        "y": round(potency_at_time(100.0, dr["k"], horizon_days * i / steps, d_order), 3),
                    }
                    for i in range(steps + 1)
                ]
                val_str, dur_unit = _format_duration(dt90)
                series.append(
                    {
                        "id": drug["id"],
                        "label": drug["name"] if len(selected_drugs) > 1 else f"What-If ({temp_c:.1f} °C / {rh:.0f}% RH / pH {ph:.1f})",
                        "color": SERIES_COLORS[idx % len(SERIES_COLORS)],
                        "dashed": False,
                        "points": pts,
                        "marker": {
                            "x": round(dt90 / x_scale, 2),
                            "y": spec_limit,
                            "label": f"t90: {val_str} {dur_unit}",
                        },
                    }
                )
                table_rows.append(
                    {
                        "drug": drug["name"],
                        "k_day": f"{dr['k']:.2e}",
                        "t90": f"{val_str} {dur_unit}",
                        "accel": f"{dr['acceleration_vs_baseline']:.2f}x",
                    }
                )

        chart = {
            "x_label": x_label,
            "y_label": "Remaining Potency (%)",
            "x_unit": x_unit,
            "y_unit": "%",
            "threshold": {"y": spec_limit, "label": f"Spec Limit ({spec_limit:.1f}%)"},
            "series": series,
        }

    # Standard KPIs (unless excursion already added primary ones, still include rate & acceleration)
    t90_val, t90_unit = _format_duration(t90_days)
    t50_val, t50_unit = _format_duration(t50_days)
    accel = rates["acceleration_vs_baseline"]
    if view_mode != "excursion":
        pct_change = ((t90_days - base_t90_days) / base_t90_days * 100.0) if base_t90_days > 0 else 0.0
        kpis.append(
            {
                "label": f"Shelf Life (t{int(round(spec_limit))})",
                "value": t90_val,
                "unit": t90_unit,
                "delta": f"{pct_change:+.0f}% vs baseline",
                "status": "success" if pct_change >= -5 else ("warning" if pct_change >= -40 else "danger"),
            }
        )
    kpis.extend(
        [
            {
                "label": "Rate Constant (k)",
                "value": f"{rates['k']:.2e}",
                "unit": "1/day",
                "delta": f"{accel:.2f}x vs baseline",
                "status": "info" if accel <= 1.2 else ("warning" if accel <= 4.0 else "danger"),
            },
            {
                "label": "Half-Life (t50)",
                "value": t50_val,
                "unit": t50_unit,
                "delta": f"Order {order}",
                "status": "info",
            },
        ]
    )
    if custom_formula:
        kpis.append(
            {
                "label": custom_label,
                "value": f"{custom_val:.3g}" if custom_val is not None else "Error",
                "unit": custom_unit if custom_val is not None else "",
                "delta": custom_error or custom_formula,
                "status": "danger" if custom_error else "success",
            }
        )

    factors = [
        {"name": "Temperature", "factor": round(rates["temp_factor"], 3), "detail": f"{temp_c:.1f} °C (ref {primary['t_ref_c']} °C, Ea={primary['ea_kj_mol']} kJ/mol)"},
        {"name": "Humidity", "factor": round(rates["rh_factor"], 3), "detail": f"{rh:.0f}% RH (ref {primary['rh_ref']}%, B={primary['b_rh']})"},
        {"name": "pH", "factor": round(rates["ph_factor"], 3), "detail": f"pH {ph:.1f} (opt {primary['ph_opt']}, α={primary['alpha_ph']})"},
    ]

    normalized_spec = {
        "title": spec.get("title") or f"{primary['name']} — What-If Stability Analysis",
        "description": spec.get("description") or primary["notes"],
        "view_mode": view_mode,
        "drug_ids": [d["id"] for d in selected_drugs],
        "controls": controls,
        "presets": presets,
        "sweep_param": spec.get("sweep_param"),
        "sweep_min": spec.get("sweep_min"),
        "sweep_max": spec.get("sweep_max"),
        "sweep_steps": spec.get("sweep_steps"),
        "sweep_metric": spec.get("sweep_metric"),
        "horizon_days": spec.get("horizon_days"),
        "custom_formula": custom_formula,
        "custom_formula_label": custom_label,
        "custom_formula_unit": custom_unit,
    }

    summary_lines = [
        f"### {normalized_spec['title']}",
        f"- **Mode**: `{view_mode}` | **Drugs**: {', '.join(d['name'] for d in selected_drugs)}",
        f"- **Conditions**: {temp_c:.1f} °C, {rh:.0f}% RH, pH {ph:.1f}, spec limit {spec_limit:.1f}%",
        f"- **Primary Result ({primary['name']})**: Shelf life t{int(round(spec_limit))} = **{t90_val} {t90_unit}**, k = `{rates['k']:.3e}` /day ({accel:.2f}x vs label baseline).",
    ]
    if custom_formula and custom_val is not None:
        summary_lines.append(f"- **{custom_label}**: `{custom_val:.4g} {custom_unit}` (formula: `{custom_formula}`).")

    return {
        "spec": normalized_spec,
        "drugs": selected_drugs,
        "available_drugs": [{"id": d["id"], "name": d["name"], "formulation": d["formulation"]} for d in all_drugs],
        "kpis": kpis,
        "chart": chart,
        "factors": factors,
        "table": table_rows,
        "summary_text": "\n".join(summary_lines),
    }

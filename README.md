# Drug Stability What-If MCP Server (Pure Python + MCP Apps PoC)

A proof-of-concept **pure-Python MCP server** (no Node.js required) that implements the open **MCP Apps** standard (`SEP-1865` / `@modelcontextprotocol/ext-apps`) so it works in any MCP Apps–capable chatbot (Antigravity, Claude, ChatGPT, VS Code, etc.).

Users can query a SQLite database of pharmaceutical degradation parameters, run modified Arrhenius stability calculations, and interact with a **real-time dynamically generated What-If UI** directly inside the chat interface.

## Architecture

- **`db.py`**: SQLite database (`data/drugs.db`, auto-seeded with 7 drugs: Aspirin, Amoxicillin, Insulin Glargine, Ascorbic Acid, Epinephrine, Ibuprofen, Omeprazole) plus persisted what-if `scenarios`.
- **`engine.py`**: Modified Arrhenius kinetics engine:
  $$k(T, \text{RH}, \text{pH}) = k_{\text{ref}} \cdot \exp\left[-\frac{E_a}{R}\left(\frac{1}{T} - \frac{1}{T_{\text{ref}}}\right) + B(\text{RH} - \text{RH}_{\text{ref}}) + \alpha\,|\text{pH} - \text{pH}_{\text{opt}}|\right]$$
  Supports 0th/1st/2nd-order kinetics, shelf-life ($t_{90}$) & half-life ($t_{50}$), thermal excursion modeling, parameter sweeps, multi-drug comparisons, and an AST-whitelisted safe custom formula evaluator.
- **`server.py`**: `MCPServer` (`mcp` v2 Python SDK) exposing:
  - **Model-facing tools**: `list_drugs`, `query_drug_database` (read-only SQL), and `create_what_if_app` (linked to `ui://drug-stability/what-if.html`).
  - **App-only tools** (`visibility: ["app"]`): `app_recalculate`, `app_save_scenario`, `app_list_scenarios`, `app_delete_scenario`.
  - **UI resource**: `ui://drug-stability/what-if.html` (`text/html;profile=mcp-app`), assembled as a single self-contained HTML file by inlining the vendored `@modelcontextprotocol/ext-apps` browser bundle (zero external CDN calls, works under strict `default-src 'none'` CSP).
- **`ui/app.html`**: Schema-driven real-time What-If UI (vanilla JS + inline SVG charts) that dynamically builds controls, presets, KPIs, and plots from each tool call, adapts to the host's light/dark theme, and calls `app_recalculate` live as sliders move.

## Setup & Verification

```bash
# Sync isolated Python 3.12 environment via uv (does not touch system Python)
uv sync --python 3.12

# Run test suite
uv run pytest -v
```

## Running the Server

### 1. Local desktop chatbots (`stdio` — default)

```bash
uv run python server.py --transport stdio
```

Example MCP client config (Antigravity, Claude Desktop, Cursor, etc.):

```json
{
  "mcpServers": {
    "drug-stability": {
      "command": "uv",
      "args": ["--directory", "/Users/gwang/Codes/db_mcp", "run", "python", "server.py"]
    }
  }
}
```

### 2. Web / remote chatbots (`streamable-http`)

```bash
uv run python server.py --transport streamable-http
```

## Example Prompts to Try in Chat

- *"Show me Aspirin degradation at 35 °C and 75% RH, and give me sliders for temperature and humidity."*
- *"Simulate a 48-hour thermal excursion at 40 °C for Insulin Glargine and let me adjust spike duration and temperature."*
- *"Sweep temperature from 5 °C to 45 °C comparing shelf life of Aspirin, Amoxicillin, and Ibuprofen."*
- *"Add a custom safety-margin multiplier slider (0.5 to 1.0) and compute `t90_months * safety_margin` for Epinephrine."*

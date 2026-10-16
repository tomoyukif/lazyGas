# agentic_eval（2026-10-15）

- `peak_set.md` / `peak_set.yaml` — 人手採点用 peak セット（確定）
- **Phase 0 ベースライン HTML/M16** — **スキップ（後回し）**  
  ヘルパ復元後も、ユーザー指示により HTML ベースラインは後でコミット遡行して再実行。  
  スクリプト: `../00_phase0_baseline.R`（LLM 必須；`use_llm` フラグなし）
- **Phases A–G** — 実装コミット済み（`agentic`）。Phase 0 HTML と人手 M5 採点は残件。
- **運用:** nollm は `listCandidate()` まで → `llm_report()` で LLM 経路。LLM 不通はエラー。
- 計画正本: `.cursor/plans/agentic_capability_upgrade_plan.md`（gitignore）
- ADR: `docs/adr/adr_agentic_evidence_quality_gate.md`

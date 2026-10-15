# 人手採点用 peak セット（M5 / M5b / M5c）

固定日: 2026-10-15  
用途: agentic 改修の前後で**同じ peak だけ**を人手採点する。  
コーパス: Phase 1 主系列（JRC/WRC masked）— `ai_assited_genetics/demo/stores/wrcjrc_gwas_masked/`  
ソフト: lazyGas `agentic` @ `aca974d`（ベースライン再取得時は SHA を並記）。

採点は常に下表の `set_id` のみ。表外 peak の点数は副指標に混ぜない。

## 必須ルール

各形質について、次を**必ず**含む。

1. **最大 peak（リードマーカー）** — `peakcall/peaks_*.parquet` の `peak_variant_ID`（リード）について、同コーパス `scan/*.parquet` の **`negLog10P` が最大**の `peak_ID`（同値なら `peak_ID` 昇順）。**遺伝子行にアサインされた negLog10P は使わない。**  
2. **gold locus** — Layer B 定義（gold gene の \|dist2peak\| 最小 peak）  

最大 peak ≠ gold locus のときは **両方**を別 `set_id` で載せる。

### 形質ごとの最大 peak（リードマーカー・再確認済み）

出典: masked store の peak lead × scan（`phase1_validMar` で行整列）。2026-10-15 再計算。

| 形質 | 最大 peak_ID | リード variant | lead −log10P | 対応 set_id | gold locus |
|------|--------------|----------------|--------------|-------------|------------|
| Amylose content | **1** | 8183173 | **61.367** | P-AMY-MAX | peak **2**（別 ID） |
| Leaf width | **1** | 6537162 | **14.261** | P-LW-G | 同（peak 1） |
| Heading date | **1** | 1636344 | **13.097** | P-HD-G | 同（peak 1） |

参考（誤用しやすい値）: Amylose peak 1 の**遺伝子**行 negLog10P は ≈7.14。peak 2 の遺伝子 max ≈24.0。いずれもリード最大の判定には使わない。

## コア — 最大 peak ＋ gold locus

| set_id | 形質 | peak_ID | 役割 | 注目遺伝子 | 備考 |
|--------|------|---------|------|------------|------|
| P-AMY-MAX | Amylose content | **1** | **最大 peak（リード）** | `Os06g0133000` (Waxy) | 候補 1 遺伝子のみ。リード −log10P=61.4。叙述がリード強さと候補の薄さのギャップをどう書くか（M5） |
| P-AMY-G | Amylose content | **2** | gold locus（Waxy） | `Os06g0133000` (Waxy) | \|dist\| 最小。gold `#1`。リード −log10P=24.0（最大ではない） |
| P-LW-G | Leaf width | **1** | **最大 peak** + gold（NAL1） | `Os04g0615000` (NAL1) vs `#1` `Os04g0612600` | gold は `#3`（M5 / M5b） |
| P-HD-G | Heading date | **1** | **最大 peak** + gold（HESO1） | `Os01g0846450` (HESO1) vs `#1` `LOC_Os01g57800` | gold は `#2`（M5 / M5b） |

## 拡張 — 対戦・矛盾の見え方用

| set_id | 形質 | peak_ID | 役割 | 注目遺伝子 | 備考 |
|--------|------|---------|------|------------|------|
| P-AMY-D | Amylose content | **22** | 近接対戦 | `#1` `Os12g0169100` vs `#2` `Os12g0171200` | composite 差 ~0.003。M5b 向き |
| P-LW-A | Leaf width | **20** | 大規模非 gold | `#1` `LOC_Os02g16050` | M5c 向き。最大 peak ではない |

## 採点メモ

| 指標 | いつ採点するか | このセットで見る観点 |
|------|----------------|----------------------|
| M5 | ベースライン〜叙述改修後 | まず各形質の最大 peak（P-AMY-MAX / P-LW-G / P-HD-G）＋ gold（P-AMY-G） |
| M5b | アイデア 7 後 | P-LW-G / P-HD-G / P-AMY-D |
| M5c | アイデア 2・3 後 | コア全件 + P-LW-A |

ベースライン時点で対戦 UI が無ければ M5b は「未採点」、要確認 UI が無ければ M5c も「未採点」でよい。**set_id は変えない**。

## 非採用（意図的に外したもの）

- Heading date の信号が弱い巨大 peak（例: 28, 34）— リード最大は 1  
- Leaf width peak 33 — gold / リード最大は peak 1  
- Kuroha / Matsuoka / `inst/extdata` 合成デモ — 本セットと混ぜない  

再スキャンで peak_ID が変わったら改訂し、リード −log10P も masked store から再計算する。

# TEBoundAudit v0.1.0 · Track 3 冻结证据索引

**六份独立归档，三个验证范围。** 只有 Tier 1 具有预设真值。Tier 3A 和 3B 是两种基因组的候选审计，均无外部真值。**Col-0 五条核染色体只运行 A 组，未使用 Col-0 RNA。** 全部草案供人工审阅，未修改原 GFF3。本索引记录产生证据时的 Git 快照，不能将历史运行算作 v0.1.0 的新实验。

| 验证范围 | 统计单位 | 冻结证据 |
|---|---|---|
| Tier 1 · 三组合成基准 | 每组 120 个事件，10 个模板各 12 场景 | 三个 `p1.*` 原始包及 rc1 包内 `gate/regression/` |
| Tier 3A · 萝卜 NAU-RG，Chr1–Chr9 | 46,718 个配对事件。a6 重审同一批 B 组，rc1 只回归其中 8 个裂分 | a5、a6 包及 rc1 包内 `nau/` |
| Tier 3B · 拟南芥 Col-0，核染色体 1–5 | 10,205 个 A 组事件，覆盖 10,552 个正式基因 | rc1 包内 `genome/`、`Chr1/` 至 `Chr5/` |

## 归档与校验

[MASTER_SHA256SUMS.txt](MASTER_SHA256SUMS.txt) 只列最终压缩文件。`runs/` 不随 Git 源码分发。外审时需另行取得对应归档，按下表路径放在仓库根目录下，保留大小写。三个 rc1 任务共用一个包。不要把旧封包、解包副本或复跑输出加入这份清单。

| 包 | 仓库根目录下的路径 | 字节 | 归档 SHA-256 |
|---|---|---:|---|
| 主组 | `runs/p1.mdARXBWJ.tar.gz` | 38,329,722 | `d941c3ab7121352e5515c05403e43030306a59930429c7ce41f057085a776116` |
| 首次分化 | `runs/p1.SIJ0CltD.tar.gz` | 37,802,715 | `5428eebfb6e0ef79e4bf472e5493ad9085668fd13a5bdffa2b1e48833cbf6619` |
| 独立留出 | `runs/p1.pS8QyJgQ.tar.gz` | 38,646,660 | `449a47c37c014e7e2a1e322929f24799f91e6bfad363856c467f4b7e1aa0f282` |
| a5 | `runs/a5.5Zr0SRl6.review.488599.tar.gz` | 255,163,968 | `a88623cbe68167e4770639ff8171e99964ba4f4a8ac00d8c9a0cd5ddd824a419` |
| a6 | `runs/a6.fLMXGIzD/a6.fLMXGIzD.review.tar.gz` | 88,914,939 | `2cb2776d59cb1c2a8ca6473c841c6ffb86b0cc5344b3c4945bb3a8069bd7865d` |
| rc1 | `runs/rcseal.CcMu4CSy/rcseal.CcMu4CSy.tar.gz` | 530,892,064 | `c072a2cb0029d895ed21ed480f442a85a461570aa00236b6d6f1c5ef64660caa` |

在仓库根目录运行以下命令，预期六项均通过。若缺少归档，应先补齐文件，保留原清单。

```bash
sha256sum -c docs/MASTER_SHA256SUMS.txt
```

下一层核对的是各包工作目录内的 `SHA256SUMS.txt`。前三包使用历史名称作顶层目录，a5 的顶层目录带封包作业号，a6 和 rc1 均包含名为 `review/` 的目录，须分开解压。rc1 还在 `review/` 外附有封包时生成的 `RECHECK.json`。

| 包 | 工作目录 | 清单项数 | 清单文件 SHA-256 |
|---|---|---:|---|
| 主组 | `p1.mdARXBWJ/` | 556 | `b87582ffae9a7eb7f359b5796b54cadafe227ac631a796a76f1f4ff0aba8883e` |
| 首次分化 | `p1.SIJ0CltD/` | 556 | `85beef687c08b1d42df007f69ef34b2788855c79e8b0287742eb300b6e73e39a` |
| 独立留出 | `p1.pS8QyJgQ/` | 632 | `b0f93a8919973cde684b8968072c76415d441016b654951b5bdaf2d99cee993f` |
| a5 | `a5.5Zr0SRl6.review.488599/` | 1,362 | `e11bb0e6640b0afac720c11242ed036f9e3c336b03cf564d5330673c94272592` |
| a6 | `review/` | 522 | `bd5e0aadeee1d5d05b12e0c8e48d7806947686c6935554d4cc00901b8526ce8a` |
| rc1 | `review/` | 1,059 | `afa1a13e1cb0de3d07a6c1ab18f6be27b49668e3e92f54554749a76c8e231c4e` |

校验和可检查文件是否与冻结记录一致。若需确认来源，还应从可信发行渠道独立取得本索引及其版本。包内的 `SOURCE_SHA256SUMS.txt`、原始投影清单和输入锁可能引用集群文件，不能用于替代包内顶层清单。

每份复核使用归档自带的 `config/defaults.toml`。四个配置版本的 SHA-256 可用来识别混用的输入。

| 版本 | 配置 SHA-256 |
|---|---|
| 三份原始合成基准 | `a7111f238b41f271c8b3e1efeebf787d0958d6fee1df380a256b0d7af7999993` |
| a5 | `7d33eeac32ee4a504e0c0ef779507025341167d5d4259ff78fadb65b0d5a77e6` |
| a6 | `f488a7f6f1601375c662f6d9ee5e3cce03574b92dd7c8d2a15cf04581ddc002d` |
| rc1 | `9fe43125851f064057a4a3acf6bfb687670caa26f479d034f0a43ef95ccd02e7` |

## Tier 1 · 合成基准与 rc1 回归

每组用清洗后的 27,307 条 Col-0 宿主参考检索 NAU-RG 来源的合成窗口。模板和参考有真实跨属分化，插入、转录证据和域证据为模拟。每组 150 个模型基因归入 120 个事件。统计按事件，场景 09–12 共 40 个预期弃权，非预期弃权的分母为其余 80 个事件。

| 原始运行 | Git commit | LSF | 原始正确数 | rc1 正确数 | rc1 总弃权 | rc1 非预期弃权 |
|---|---|---:|---:|---:|---:|---:|
| `p1.mdARXBWJ` · 主组 | `c8edbaa31bc2151bde2034dc99cbc2fcc4c83a63` | 488263 | 120/120 | 120/120 | 40/120 | 0/80 |
| `p1.SIJ0CltD` · 首次分化 | `6bdd623fbe118b92da9c5ef94df726f7440ecb8f` | 488264 | 112/120 | 118/120 | 42/120 | 2/80 |
| `p1.pS8QyJgQ` · 独立留出 | `54d242651151c274a24a08e8a1412f99cda29faa` | 488284 | 116/120 | 116/120 | 44/120 | 4/80 |

- 三包的 `REVISION` 和 `PARAMETERS.json` 记录原始提交及作业。主组 488260（`3daaa38`）是早先的同组运行，21 项内容比对见 `p1.mdARXBWJ/REPRODUCIBILITY.tsv`。首次分化组从 112 提升至 118 发生在 a2，留出包 `regression/` 保存了前两组的回归记录。
- rc1 的 `rcgate.MHyShtA0` 由 LSF 489015 执行，提交 `0fce9c50395f6b5bcb81efe100be94527be66d5d`。154 项单测通过，三组使用同一批真值重新扫描、投影、审计和评分。与 a6 逐事件比较共 360 条，变化 0，新增错误 0。逐条对照见 `gate/regression/events.tsv`，分组结果见 `gate/regression/summary.tsv`。重复评分不增加样本。
- rc1 每一组的误清除为 0/20（场景 06、12），完整对照误判伪影为 0/20（07、08），串联旁系误裂分为 0/10（08）。三者的事件级 Wilson 双侧 95% 区间上限分别为 16.11%、16.11%、27.75%。同一模板内的场景相关，零观察值不能外推为真实基因组零风险。

详见[原始主组与分化组](PHASE1_RESULTS.md)、[独立留出与旧组复测](PHASE15_RESULTS.md)及各评分目录下的 `metrics.tsv`、`confusion_matrix.tsv` 和 `redlines.tsv`。

## Tier 3A · 萝卜 NAU-RG 九条染色体

**a5 建立全量 A/B 对照。** A 使用同源投影与结构域，B 在相同事件上加入 13 份 RNA-seq BAM（12 份 fr-firststrand、1 份 unstranded）。54,221 个基因中，47,657 个进入正式审计，3,990 个在初筛窗外，2,574 个拆簇后迁出。23,310 个父窗拆成 49,292 个子事件，迁出后为 46,718 个正式事件，其中 36,779 个邻近明确 TE，9,939 个仅邻近不确定重复。两臂共享分母。

| 冻结步骤 | Git commit | LSF 作业及范围 |
|---|---|---|
| `a5.5Zr0SRl6` 分类与门控 | `3fca587c1ab18cf75f5e632e22b743538f46f771` | 488508，123 项单测及三组回归 |
| 首轮驱动 | `df83bc30a72dafddf7ed756318285c26819ae7d5` | 488509–488513 在旧 Bash 的空数组展开处中断，完成部分经摘要核实后复用 |
| 续跑计算脚本 | `a5cdeac9b6f0adbfcc7f17bbbc723cfc1a445404` | Chr1 为 488516，Chr2–5 依次为 488522–488525，Chr6–9 依次为 488517–488520 |
| 实际登录提交脚本 | `0f7038cce7a0ac15a6a0538c72b4724fc65cd459` | 对应上述续跑作业。原提交脚本引号有误，计算节点脚本一致 |
| Chr1 汇总试算 | `7564e8147d83888dcc0d51dfa675cecfc4f7ba38` | 488521 |
| 汇总与 BAM 抽查 | `710c276ab37ec6e884b439dc1a5d40ac4478e1de` | 488557 汇总，488572 独立复算 |
| 最终封包 | `96d39c4ebec9c62946719a673f52a90451b488ef` | 488599，取代因提交脚本差异中止的 488595 |
| a6 测试 | `a36d9989a22225af30a90a1c2b045d9e3a158b5f` | 488772，143 项单测及三组回归 |
| `a6.fLMXGIzD` B 组复测 | `80bc660fe244870dc95e5fff5b13fb2bda93f8e4` | 488773，复用 a5 证据，未重跑 A 组 |
| a6 最终封包 | `cb1ad68a7cc5d84fa08fef4dabd56928550b15fc` | 488815，取代 488812 的大小写冲突包 |
| rc1 定向裂分回归 `rcnau.DoJqSklK` | `34fe4f082f512db6d793ac1ea99251a13b3367cd` | 489016，仅重取 a6 B 组 8 个正式裂分的证据 |

a5 的 `JOBS.tsv`、`LSF_RESOURCES.tsv`、`SUBMISSION_NOTE.md` 和 `*.target` 区分各次作业与快照。Chr1 核对并复用了既有同源投影，Chr2–9 逐窗检索全库。各染色体均重新检索结构域、生成两臂证据与结论。a6 的 `gate/REVISION`、`REVISION` 和 `BUNDLE_REVISION` 分别对应测试、复测与封包。

| 全量结果 | a5 A | a5 B | a6 B |
|---|---:|---:|---:|
| 正式事件 | 46,718 | 46,718 | 46,718 |
| 裂分 / 截断 | 17 / 131 | 11 / 99 | 8 / 93 |
| 外显子化候选 | 0 | 220 | 220 |
| 弃权 | 37,777 | 37,595 | 37,604 |
| 实际导出草案 | 148 | 110 | 101 |

- a5 的 `genome/counts.tsv` 与 `genome/gene_ownership.tsv` 给出分母。按任一转录本明确 TE 与 CDS 的重叠占比 ≥10%、每事件计一次，基线拟清除 385 个事件，含 41 个 B 组外显子化候选。39 个具有 RNA 支持的结构候选均未越线，其中 27 个导出，12 个仍弃权。`genome/topics/` 提供专题表。BAM 实读抽查另取 32 个事件、416 行样本记录，见 `genome/recount/`。
- a6 在原 148 个结构候选中复核 1,924 行逐样本记录。原接头保护触发 14 个事件，5 个已弃权，9 个从导出集撤回。保留的 101 份包括全部 27 份 RNA 支持草案。核对 `comparison/veto_events.tsv`、`comparison/prior_proposals.tsv` 和 `genome/B/proposed_fixes.gff3`。`draft_review` 表示审查状态，实际导出需核对 `fix_id` 和 GFF3。
- rc1 在上述 8 个裂分中复核了全部 8 × 13 = 104 行样本记录。标签、审查状态、支持样本及导出资格均未变化，其中 6 个为 `REVIEW_ONLY`，2 个为 `RNA_SUPPORTED_RECOVERY`。见 rc1 包 `nau/splits.tsv`、`nau/draft_support.tsv`、`nau/summary.json`。这一结果仅覆盖 8 个裂分，不能据此报告 rc1 全基因组 B 组结果。

详见 [a5 全量配对审计](PHASE2C_RESULTS.md)与 [a6 原接头保护复测](A6_RESULTS.md)。冻结运行的旧文档称此部分为 Phase 2C。

## Tier 3B · 拟南芥 Col-0 五条核染色体

**仅 A 组。无 Col-0 RNA，无外部生物学真值。** TAIR10 的 1–5 号核染色体使用原 EDTA 轨道和 53,625 条洁净 NAU-RG 参考，未纳入 Mt 和 Pt。rc1 将明确 MITE 纳入 TE，从扫描开始重跑五条染色体。此前的 a6 Chr4 试点只作历史对照，不能与全核结果相加。

| rc1 冻结步骤 | Git commit | LSF |
|---|---|---|
| 逐染色体扫描、投影与审计 | `192d9c0d71c060eccdea815983320471f716874b` | 按核染色体 1–5 依次为 489020、489023、489022、489019、489021 |
| `rccensus.4n83HZu9` 原注释盘点 | `fbbf76e405dae48e37fdf2e3dc81a88ce73880d1` | 489024 |
| `rcsummary.KJF22DJy` 合并与原始投影检查 | `074adb5a41c7fb62f173e6f5bb8a0e65d61db052` | 489060 |
| `rcreview.Y66BgNzq` 草案与替代参考复核 | `d80ea870e5765371b33044969468b6ff8293cc01` | 489064 |
| `rcseal.CcMu4CSy` 封包及离线复算 | `aa72835dfbcbebbafda28ed465573da2f55a57ad` | 489066 |

- `resources.tsv`、`Chr*/REVISION` 及 `SEAL_REVISION` 记录作业与提交。`genome/by_chromosome.tsv` 按染色体核对 27,445 个核 gene。其中 25 个非翻译基因单列。27,420 个核编码基因中，13,158 个在初筛窗外，3,710 个拆簇后迁出，10,552 个纳入审计。6,487 个父窗拆成 13,915 个子事件，迁出后为 10,205 个正式事件，涉及 18,126 条转录本。
- `genome/A/audit.tsv` 中共有 8,192 个弃权，360 个带显式保护，包含 359 个驯化冲突及 1 个独立参考冲突。10% 基线拟清除 1,469 个事件。取同一转录本同时有强宿主匹配、坐标越线和自身驯化冲突保护的交集，得到 575 条转录本、365 个基因、358 个事件。三种计数对应同一证据集，见 `details/guard_transcripts.tsv` 与 `details/guard_genes.tsv`。
- 独立参考冲突阻断 MOS1/NBR1。正式结果保留 4 个裂分、2 个截断和 11 个纯 TE 候选，实际导出 5 份只读草案。`panel/landmarks.tsv` 另列 22 个经典位点，只有 3 个进入正式审计，均弃权且无显式保护。缺少转录输入时，外显子化的零判定不能解释为该现象不存在。候选重叠、弃权和草案数量均不能换算为误删率、保护灵敏度或修复正确率。

详见 [Phase 3B 报告](PHASE3B_RESULTS.md)。[Phase 3A](PHASE3A_RESULTS.md) 对应先前的 Col-0 Chr4 试点，与本索引中的萝卜 Tier 3A 属于不同范围。

## 离线复核入口

以下 Bash 片段从仓库根目录开始，依次在同一个终端执行。使用 Python 3.11 及以上版本、GNU tar、sha256sum 和 cmp。脚本均来自对应归档，不依赖安装后的 CLI。建议使用 Linux，集群上请在计算作业内执行。新输出统一写到单独的临时目录，已知结果均保留原样。

### 1. 解包并核对每份归档的内部清单

```bash
set -euo pipefail
sha256sum -c docs/MASTER_SHA256SUMS.txt
work=$(mktemp -d)
work=$(cd "$work" && pwd -P)
printf 'review_root=%s\n' "$work"
panels=(p1.mdARXBWJ p1.SIJ0CltD p1.pS8QyJgQ)
a5="$work/a5.5Zr0SRl6.review.488599"
a6="$work/a6/review"
rc="$work/rc1/review"
mkdir "$work/a6" "$work/rc1"
for name in "${panels[@]}" a5.5Zr0SRl6.review.488599
do
  tar -xzf "runs/$name.tar.gz" -C "$work"
done
tar -xzf runs/a6.fLMXGIzD/a6.fLMXGIzD.review.tar.gz -C "$work/a6"
tar -xzf runs/rcseal.CcMu4CSy/rcseal.CcMu4CSy.tar.gz -C "$work/rc1"
for dir in "$work"/p1.* "$a5" "$a6" "$rc"
do
  (cd "$dir" && sha256sum --quiet -c SHA256SUMS.txt)
done
```

### 2. 对三组原始输出和 rc1 回归分别评分

每一组先逐字节核对两份真值，再按版本调用独立评分器。预期所有 `cmp` 均一致。日志和运行时间不参与逐字节比较。

```bash
rescore_panel() {
  local dir=$1 truth=$2 output=$3 file
  python3 -B "$dir/score/score.py" --truth "$truth" \
    --predictions "$dir/result/audit.tsv" --config "$dir/score/defaults.toml" --out "$output"
  for file in confusion_matrix.tsv metrics.tsv events.tsv redlines.tsv
  do
    cmp "$dir/score/$file" "$output/$file"
  done
}
for name in "${panels[@]}"
do
  old="$work/$name"
  new="$rc/gate/regression/$name"
  cmp "$old/sim/truth.tsv" "$new/truth.tsv"
  rescore_panel "$old" "$old/sim/truth.tsv" "$work/original/$name"
  rescore_panel "$new" "$new/truth.tsv" "$work/rescored/$name"
done
```

### 3. 复核两种真实基因组的冻结结果

```bash
python3 -B "$a5/cluster/a5_replay.py" "$a5"
python3 -B "$a6/cluster/a6_verify.py" "$a6"
python3 -B "$rc/cluster/rc_verify.py" "$rc" > "$work/recomputed_rc1.json"
```

| 入口 | 可在包内复核的内容 | 预期结果 |
|---|---|---|
| `a5_replay.py` | 基因归属、A/B 同分母、标签及原因、坐标基线、三张专题表和分层汇总 | 重建 5 张表，逐字节一致 |
| `a6_verify.py` | 由包内 a5 旧证据重算原接头否决，核对两版事件、草案及 GFF3 | 核对 46,718 个事件，重建 11 张表，`independent_comparison` 为 `PASS` |
| `rc_verify.py` | Col-0 的 EDTA 区间、CDS 交集、保护归属、分层、合并和草案 | `status` 为 `PASS`。可与 `$work/rc1/RECHECK.json` 对照 |

### 4. 跨包核对萝卜 8 个裂分与 104 条样本记录

`rc_verify.py` 核对 Col-0 全核结果。以下检查独立读取 a6 B 组正式表，先确定裂分集合，再按事件和样本核对 rc1。它只比对归档值，不重读 BAM。

```bash
python3 -B - "$a6" "$rc" <<'PY'
import csv
import sys
from pathlib import Path

a6, rc = map(Path, sys.argv[1:])
csv.field_size_limit(64 << 20)

def read(path):
    with path.open(encoding="utf8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")

def unique(rows, fields):
    data = {}
    for row in rows:
        key = tuple(row[k] for k in fields)
        if key in data:
            raise ValueError(key)
        data[key] = row
    return data

old = unique((r for r in read(a6/"genome/B/audit.tsv") if r["label"] == "TE_SPLIT_GENE"), ["event_id"])
new = unique(read(rc/"nau/splits.tsv"), ["event_id"])
if old.keys() != new.keys() or len(old) != 8:
    raise ValueError("split roster")
for key, a in old.items():
    b = new[key]
    before = (a["label"], a["draft_review"], a["draft_rna_samples"], a["fix_id"] != ".")
    after = (b["rc_label"], b["rc_draft_review"], b["rc_samples"], b["writable"] == "true")
    if before != after or a["gene_ids"] != b["gene_ids"]:
        raise ValueError(key)
samples = ["event_id", "sample"]
prior = unique((r for i in range(1, 10) for r in read(a6/f"Chr{i}/B/result/draft_support.tsv")
                if (r["event_id"],) in old), samples)
review = unique(read(rc/"nau/draft_support.tsv"), samples)
libraries = {r["sample"] for r in read(a6/"replay/libraries.tsv")}
expected = {(e, sample) for (e,) in old for sample in libraries}
if len(libraries) != 13 or prior.keys() != expected or review.keys() != expected:
    raise ValueError("event and sample coverage")
for key, row in prior.items():
    if review[key] != dict(row, a6_columns_identical="true"):
        raise ValueError(key)
print("PASS", len(old), "splits", len(review), "sample records")
PY
```

**复核边界。** 精简包可检验归档数据的一致性。重新生成全库 miniprot 投影、HMM 检索或 RNA 片段计数仍需要相应原件、索引和软件环境。a5 的 `RAW_PROJECTIONS.tsv`、rc1 的 `Chr*/raw_projections.tsv` 记录集群原始文件。历史输入路径保留用于追溯。合成评分以外的真实事件不具备可计算准确率的独立真值。

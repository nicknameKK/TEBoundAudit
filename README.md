# TEBoundAudit

植物基因组 TE–基因边界只读审计工具。输入是已有基因模型、未屏蔽参考序列和重复注释。设计目标是识别可能的吞并、裂分、截断与纯 TE 误注，保护有证据的真实外显子化，并保留弃权。

**当前阶段**　仅完成 Phase 0 盘点。Phase 1 处于参数审阅阶段，尚无可执行的审计 CLI、单测或基准结果。未发布到公共仓库。

- [Phase 0 集群与数据记录](docs/PHASE0.md)
- [Phase 1 架构、阈值和验收提案](docs/PHASE1_DESIGN.md)
- [参数草案](config/defaults.toml) · [audit.tsv 字段字典](docs/AUDIT_SCHEMA.tsv)

集群工作目录为 `/gss1/home/radishlab6014/workstation/TEBoundAudit`。原始文件只读，证据记录位于独立的 `runs/` 子目录，不纳入源代码版本库。每次复核均应使用对应作业的配置与源码快照。

## 盘点入口

在已初始化 LSF 的登录终端，从项目根目录执行 `bash cluster/submit_phase0.sh` 可新建一次盘点。该入口仅提交一份 `normal` 单节点单核作业。当前已有完整结果，无需再次提交。实际计算环境和工具路径以作业的 `PARAMETERS.json` 为准。只读取元数据的小文件补核有独立记录。

## 使用边界

本工具不清洗 TE 文库，不训练或重注释基因模型，不根据坐标重叠直接清除基因。草案中的结构建议须经人工复核。未确定的蛋白库来源、未知重复类别和不可测的转录证据不得充当阴性证据。

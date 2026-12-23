---
title: 从 2019 到 2026：临床 NGS 生产工作流全面换代
tags: software
---

翻了翻自己前几年写的笔记，2019 年那会儿搭建的一套经典临床生产流程，放在当年几乎是行业标准答案。一转眼七年过去了，今年 8 月写 [miniBWA](/posts/minibwa) 时我还在说“临床生产先拿 `BWA-MEM2` 顶着，`miniBWA` 并行验证”，2024 年写 [WES 流程评估](/posts/WES_Benchmark) 时对 `DeepVariant` 也还带着点“生态不如 GATK 全”的观望。到今天（2026 年底），经过一轮轮验证和生产打磨，我已经把生产流水线整体切到了新一代工具链。

这篇文章记录从 2019 到 2026 的切换思路——覆盖遗传 / WES 与肿瘤体细胞两条主力生产线，理清每个环节为什么换、换来什么收益、以及落地时有哪些关键取舍。

---

## 遗传 / WES 工作流：2019 → 2026

2019 年经典方案：

> `fastp` → `bwa mem` → `GATK MarkDuplicates (Picard)` → `GATK HaplotypeCaller` → `ANNOVAR`

2026 年现役方案：

> `fastp` → `miniBWA` → `FastDup` → `DeepVariant` → `Ensembl VEP`（按染色体拆分并发后合并）

算下来，七年时间里五个核心环节换了四个，**唯一没动的钉子户只剩 `fastp`**。

```mermaid
flowchart LR
    subgraph Old["2019 经典生产流程"]
        direction LR
        A1[fastp] --> A2[bwa mem] --> A3["GATK MarkDuplicates (Picard)"] --> A4["(BQSR) + HaplotypeCaller"] --> A5[ANNOVAR]
    end
```

```mermaid
flowchart LR
    subgraph New["2026 现役生产流程"]
        direction LR
        B1[fastp] --> B2[miniBWA] --> B3[FastDup] --> B4[DeepVariant] --> B5["VEP (按染色体并发 + 合并)"]
    end
```

| 环节 | 2019 经典方案 | 2026 现役方案 | 核心变化 |
| --- | --- | --- | --- |
| 质控与过滤 | `fastp` | `fastp` | 保持不变：足够快、足够稳、报告顺手 |
| 序列比对 | `bwa mem` | `miniBWA` | 从传统启发式换到新一代算法与缓存友好架构，速度与内存效率大幅提升 |
| 标记重复 | `GATK MarkDuplicates` (Picard) | `FastDup` | 告别 JVM 单线程瓶颈；逻辑对齐 Picard，纯靠并行工程吃红利 |
| 变异检测 | `GATK HaplotypeCaller`（常配 BQSR） | `DeepVariant` | 省略 BQSR，准确率更有优势，且纯 CPU 运行运维可控 |
| 变异注释 | `ANNOVAR` | `Ensembl VEP`（拆染色体并发） | 脱离商业授权与旧库更新瓶颈，拥抱 `--cache` / RefSeq / MANE 生态；并发抵消单线程慢 |

整个切换思路其实就一句话：**该吃算法代际红利的地方换算法（比对、变异检测），该吃并行工程红利的地方换实现（去重、注释），已经够好的老伙计绝不瞎折腾（`fastp`）。**

---

### 逐段拆解：留下的与换掉的

#### 1. 质控过滤：`fastp` → 还是 `fastp`

2018 年我就写过 [fastp 的入门笔记](/posts/fastp)，到 2026 年它依然稳稳坐在流程第一步。

原因很简单：**`fastp` 至今仍在活跃地持续更新迭代。** 这些年中途我也测试过 [RabbitQCPlus](https://github.com/RabbitBio/RabbitQCPlus) 等新兴过滤工具，实际用下来综合表现都没有现在的 **`fastp v1.4`** 强。原生 C++ 多线程、自动接头识别、滑窗质量过滤、poly-G 裁剪，再顺手吐出结构化的 HTML 和 JSON 质控报告直接接进下游 QC 看板——既有老牌工具的稳定性，又一直在进化，确实没有换掉它的必要。

---

#### 2. 序列比对：`bwa mem` → `miniBWA`

过去几年很多人从 `bwa mem` 迁到了 `BWA-MEM2`，但后者本质上是“保持输出基本一致的工程加速”，还拿更高的内存占用（人类全基因组常见 25–30 GB 起步，高线程下更高）换取约 1.67× 的速度提升。

Heng Li 发布的 [miniBWA](https://github.com/lh3/minibwa) 则是真正的算法换代：它保留了 BWT/FM-index 和变长 seed 思路，同时融合了 `ropebwt3` 的 SMEM 算法（配合 10-mer 缓存与批处理 memory prefetch）、`minimap2` 风格的 chaining 以及 `ksw2` SIMD 对齐内核，还砍掉了大量在高度重复区域意义不大的扩展与 mate rescue 计算。

按此前 [miniBWA](/posts/minibwa) 整理过的公开论文基准（GRCh38、32 线程真实 WGS short reads）：

- **吞吐**：`miniBWA` 约 **4× 于 `BWA-MEM`**、超过 **`BWA-MEM2` 的 2×**；
- **峰值内存**：约 **8–10 GB**，与原版 `BWA-MEM` 同级，远低于 `BWA-MEM2`；
- **变异检出精度**：在论文 HG002 → GRCh38 → `DeepVariant 1.10` → GIAB Q100 测试中，相比 `BWA-MEM` 降低了 SNP FN/FP，也明显降低了 Indel FN（尤其是 **>10 bp 的 indel**），代价是少量 Indel FP 增加（后续 v0.5 又调整过 paired-end MAPQ 计算，提升了 SNP precision 并小幅平衡 sensitivity）。

不过把 `miniBWA` 真正放上临床生产，有三个前提：

1. **参考基因组不能带 ALT contig**：`miniBWA` 官方文档明确说明目前无法正确处理 alternate contigs，要求使用不含 ALT contig 的参考基因组版本。如果旧流程绑死在带 ALT/HLA 的 GRCh38 full analysis set 上，切之前一定要评估参考体系变更影响。
2. **许可证分支选择**：`master` 分支默认编进 GPL 的 `bwtgen.c`；商用/闭源场景记得使用 `make gpl=0` 编译或选用不包含 GPL 源码的 Apache2 分支。
3. **Read Group 别漏**：下游 `DeepVariant` 等工具依赖 BAM 的 `@RG` 信息（尤其是 `SM` 标签），比对时记得通过 `-R` 传齐。

---

#### 3. 标记重复：`GATK MarkDuplicates (Picard)` → `FastDup`

经典流程里，`GATK MarkDuplicates`（底层就是 Picard）一直是最让人无语的环节之一：明明只是给坐标排序好的 BAM 标个重复位，却得起个笨重的 JVM，吃着单线程 CPU 和全局排序的 I/O 慢慢磨，样本稍微深一点就成了整条流水线里最显眼的木桶短板。

这一步我切换到了 [FastDup](https://github.com/zzhofict/FastDup)（Zhang et al., *Bioinformatics*, 2025, DOI: [10.1093/bioinformatics/btaf633](https://doi.org/10.1093/bioinformatics/btaf633)）。它最打动临床生产的地方不是“有多花哨的新算法”，而是两条硬指标：

- **机制高效**：基于 C++17 和 *speculation-and-test*（投机-校验）并行框架，把读取、签名生成与配对、排序、块内去重和跨块依赖解算全部多线程化。论文在 32 线程基准下报告相对 Picard `MarkDuplicates` 最高提速约 **20×**，相对 GATK `MarkDuplicatesSpark` 也快约 **8×**，且内存占用可控；
- **结果 100% 对齐 Picard**：核心去重逻辑完全复刻 Picard `MarkDuplicates`，输出的重复标记与 `metrics` 文件与 Picard 一致（甚至为了保持严格兼容，连 Picard 在光学重复坐标解析上的溢出特性都特意保留了下来）。

对临床实验室来说，**“零算法漂移、纯吃工程提速”是风险最低的平替方案**——你不用纠结某个边缘 read 为什么这次标了重复下次没标，回归测试验证起来极其省心。使用上只有一个硬前提：输入必须是**坐标排序（coordinate-sorted）**的 SAM/BAM 文件。

> 顺便一提，老流程这一步之后往往还要跑一轮 **BQSR（碱基质量值重校准）**。切换到 `DeepVariant` 之后，BQSR 可以直接省掉了——既少一步读写整份 BAM 的重 I/O，也少维护一堆 known-sites 校准文件。

---

#### 4. 变异检测：`GATK HaplotypeCaller` → `DeepVariant`

2024 年写 [WES 流程评估](/posts/WES_Benchmark) 的时候，我还提过一句“不用 DeepVariant 的理由大概是 GATK 下游工具生态更全”。但真跑到 2026 年，无论是单样本 germline 检出还是配合 gVCF 做后续家系联合分析，[DeepVariant](https://github.com/google/deepvariant)（如 `1.10.x` 引入小模型加速等优化后）在精度、易用性和运维成本上都已经足够扎实。

换成 `DeepVariant` 后，日常生产体感最明显的变化有三点：

1. **链路更干净**：不需要 BQSR，也不再依赖动不动就得按队列规模或样本特征反复调参的 VQSR / 手工硬过滤组合；
2. **SNP 与 Indel 表现更均衡**：面对复杂局部单倍型和同源噪声区，基于深度学习图像分类的 caller 往往比传统启发式模型少踩不少坑；
3. **纯 CPU 跑得稳**：之前做 [贻鉴（YiJian）](/posts/Yijian) 的时候就专门聊过放弃 GPU 抢卡的取舍——在常规多核 CPU 实例或内网集群上，`DeepVariant` 开好分片数（`--num_shards`）就能获得稳定、可预期的交付时间，不需要为了等一张 GPU 卡把临床周期拖垮。

实操里记得显式指定 `--model_type=WES` 并传入与捕获试剂盒对应的靶区 `--regions`（通常按需加上适当 padding 以覆盖剪接位点周边）。如果需要对接家系分析（Trio）或后续队列合并，再同步开启 `--output_gvcf`。

---

#### 5. 变异注释：`ANNOVAR` → `Ensembl VEP`（按染色体拆分并发后合并）

2017 年刚入门生信时，我写过一篇 [ANNOVAR 笔记](/posts/annovar)。那时候大家图它命令简单、一张表格直接吐出来；但放到今天的临床生产场景里，它的短板越来越难受：商业授权限制、部分公共库（比如当年就吐槽过的 dbSNP）更新滞后、以及在 RefSeq / Ensembl 双转录本对齐、MANE Select 标注和标准化插件生态上越来越吃力。

所以注释这一环整体切到了 [Ensembl VEP](https://github.com/Ensembl/ensembl-vep)：

- 使用 `--cache --offline --merged` 直接吃官方预编译的本地离线缓存（同时覆盖 Ensembl 与 RefSeq 转录本模型），更新和维护省心，且完全离线不出网，符合临床数据隐私要求；
- 下游的 HGVS 命名、SO 后果分类、自定义 VCF/BED 挂载以及各种临床数据库对接生态都非常成熟。

那为什么没有一步到位换成我在 [fastVEP](/posts/fastVEP) 里介绍过的 Rust 版？原因和当时写那篇时一模一样：

1. 实验室围绕 VEP 已经沉淀了大量自定义数据库适配和解析逻辑，重写迁移本身有不小成本；
2. VEP 的 `--cache` 现成生态依然最省事；
3. **也是最现实的一点：把 VCF 按染色体拆分，并行拉起多个单进程 VEP，最后再合并回来**——在今天动辄 32 核、64 核起步的服务器上，“力大砖飞”之后注释早就不是整条 WES 流程的耗时大头了。

拆分合并时只需要留心两个工程细节：一是并发数按 CPU 核数和单进程内存合理限制（每个子任务内部不需要再开 `--fork`，把并发交给外层调度就行）；二是对没有变异的空染色体分片做好兜底处理，合并时使用 `bcftools concat` 按标准染色体顺序拼回，确保 VCF header 完全一致、输出可直接建 `.tbi` 索引。

---

### 实测耗时

以一个 **10 GB 数据量的 WES 样本**为例，在 **32 线程纯 CPU** 环境下实测端到端耗时：

| 流程版本 | 测试条件 | 端到端耗时 | 提速 |
| --- | --- | ---: | ---: |
| 2019 旧工作流 | 10 GB WES，32 线程纯 CPU | ~2 小时（~120 分钟） | 1× |
| 2026 新工作流 | 10 GB WES，32 线程纯 CPU | **~30 分钟** | **~4×** |

```mermaid
xychart-beta
    title "10 GB WES 端到端耗时对比（32 线程纯 CPU，越短越快）"
    x-axis ["2019 旧工作流 (~120 min)", "2026 新工作流 (~30 min)"]
    y-axis "耗时（分钟）" 0 --> 130
    bar [120, 30]
```

纯 CPU 环境下就能把单样本周期从 2 小时压到半小时左右，**约 4 倍提速**——而且完全不依赖 GPU 抢卡，交付预期非常稳。

---



## 体细胞工作流：2019 → 2026

2019 年经典方案：

> `fastp` → `bwa` → `GATK MarkDuplicates` → `Mutect2`（SNV / InDel）、`CNVkit`（CNV）、`Manta` / `GRIDSS`（融合） → `ANNOVAR` / `SnpEff`

2026 年现役方案：

> `fastp` → `miniBWA` → `FastDup` → `propose_variants`（`Permutect`，SNV / InDel）、`CNVkit`（CNV）、`Loligo`（融合） → `Ensembl VEP`

```mermaid
flowchart LR
    subgraph SOld["2019 经典体细胞流程"]
        direction LR
        S1[fastp] --> S2[bwa] --> S3["GATK MarkDuplicates"]
        S3 --> S4a["Mutect2 (SNV / InDel)"]
        S3 --> S4b["CNVkit (CNV)"]
        S3 --> S4c["Manta / GRIDSS (融合)"]
        S4a --> S5["ANNOVAR / SnpEff"]
        S4b --> S5
        S4c --> S5
    end
```

```mermaid
flowchart LR
    subgraph SNew["2026 现役体细胞流程"]
        direction LR
        T1[fastp] --> T2[miniBWA] --> T3[FastDup]
        T3 --> T4a["propose_variants (Permutect, SNV / InDel)"]
        T3 --> T4b["CNVkit (CNV)"]
        T3 --> T4c["Loligo (融合)"]
        T4a --> T5["Ensembl VEP"]
        T4b --> T5
        T4c --> T5
    end
```

| 环节 | 2019 经典方案 | 2026 现役方案 | 核心变化 |
| --- | --- | --- | --- |
| 质控与过滤 | `fastp` | `fastp` | 与遗传流程统一底座，持续迭代 |
| 序列比对 | `bwa` | `miniBWA` | 与遗传流程统一底座，加速并降低内存占用 |
| 标记重复 | `GATK MarkDuplicates` | `FastDup` | 与遗传流程统一底座，并行替代 JVM 单线程 |
| SNV / InDel | `GATK Mutect2` | `propose_variants`（`Permutect`） | 使用其中 Rust 重写的 `Mutect2` 候选检出模块，高速宽松地提出候选变异 |
| CNV | `CNVkit` | `CNVkit` | 保持不变：成熟稳定、适配 panel / WES 基线流程 |
| 融合 / SV | `Manta` / `GRIDSS` | `Loligo` | 自研 Rust 断点发现引擎，极速发现后交由下游按先验过滤 |
| 变异注释 | `ANNOVAR` / `SnpEff` | `Ensembl VEP` | 统一到 VEP 离线 cache 与 RefSeq / MANE 生态 |

---

### 逐段拆解（聚焦体细胞差异部分）

预处理（`fastp` → `miniBWA` → `FastDup`，参考上文）和下游注释（`Ensembl VEP`）已经和遗传 / WES 工作流拉齐了，不再重复展开，这里只聊中间三条体细胞特有的检测分支：

#### 1. SNV / InDel：`Mutect2` → `propose_variants`（`Permutect`）

过去体细胞小变异基本绑死在 `GATK Mutect2` + `FilterMutectCalls` 上，跑得慢不说，想把技术假阳性压干净还得攒一整套高质量 Panel of Normals（PoN）。

2026 年我切换到了 Broad Institute 开源的 [Permutect](https://github.com/broadinstitute/permutect)——**具体生产中用的是其中的 `propose_variants` 模块**。它本质上是 `GATK Mutect2` 引擎的 Rust 重写版，定位就是高速、宽松地把候选变异全量提出来，方便后续接自己的过滤规则。顺带一提，完整的 `Permutect` 管线还配套了一个[深度学习假阳性过滤模型](https://console.cloud.google.com/storage/browser/permutect)，主打大幅降低对大规模 PoN 的依赖（官方 README 报告完整管线在 WGS 上相对 `Mutect2` 约有 **2.4×–7.5×** 的提速，具体取决于测序深度）。

这一块我们同时在持续关注 Google 开源的 [DeepSomatic](https://github.com/google/deepsomatic)。它在 `DeepVariant` 技术路线上专门面向肿瘤体细胞场景做了适配，已经覆盖 **WGS / WES** 的 **tumor-normal** 与 **tumor-only** 模式，也单独提供了针对 **FFPE** 样本的工作流与案例（在 tumor-only 场景下结合人群频率信息来区分体细胞突变与胚系/假阳性）。后续随着模型迭代和更多真实 FFPE / panel 场景验证，很值得持续跟踪评估。

#### 2. CNV：`CNVkit` → 还是 `CNVkit`

和 `fastp` 一样，`CNVkit`（参见 [CNV 分析笔记](/posts/CNV-analysis)）是目前体细胞线里暂时没动的一环。常规 panel / WES 拷贝数分析对基线构建、可视化和下游整合的需求它都已经覆盖得足够成熟，耗时并不是大头，现阶段没有强行替换的必要。

#### 3. 融合 / SV：`Manta` / `GRIDSS` → `Loligo`

以前跑融合和结构变异，常用 `Manta` 或 `GRIDSS`。`GRIDSS` 确实稳且准，但在高深度肿瘤 panel 上太耗时间，而且常规 SV caller 把局部组装、重比对和一堆黑盒过滤规则全包在里面，偶尔会拦掉低频或单端捕获的融合。

现在直接切成了我自己用 Rust 写的断点发现引擎 [Loligo](/posts/Loligo)（[pzweuj/Loligo](https://github.com/pzweuj/Loligo)），核心理念是 **Discovery first. Compute once. Filter downstream.**——扫一遍 BAM/CRAM 快速把配对 `BND` 断点吐成标准 VCF 4.2，再交由下游配合自家 panel 的 PoN 黑名单、链方向和生物学规则过滤。在之前的测试例里，一份 **50M reads** 的 panel BAM，`GRIDSS` 需要约 **120 分钟**，而 `Loligo` 大约 **2 分钟**就能跑完。

---

### 实测耗时

以一个 **6 GB 数据量**的样本为例，在 **8 线程**环境下实测端到端耗时：

| 流程版本 | 测试条件 | 端到端耗时 | 提速 |
| --- | --- | ---: | ---: |
| 2019 旧工作流 | 6 GB 数据量，8 线程 | ~1 小时（~60 分钟） | 1× |
| 2026 新工作流 | 6 GB 数据量，8 线程 | **~15 分钟** | **~4×** |

```mermaid
xychart-beta
    title "6 GB 体细胞样本端到端耗时对比（8 线程纯CPU，越短越快）"
    x-axis ["2019 旧工作流 (~60 min)", "2026 新工作流 (~15 min)"]
    y-axis "耗时（分钟）" 0 --> 70
    bar [60, 15]
```

同样拿下了 **约 4 倍提速**，在 8 线程纯CPU环境下就把单样本分析周期从 1 小时压到了 15 分钟。


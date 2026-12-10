---
title: 从 Cromwell、miniwdl 到 Sprocket：WDL 工作流引擎的三条路线
tags: software
---

2021 年刚开始折腾生信流程引擎那会儿，我在 Snakemake 和 [WDL（Workflow Description Language）](https://openwdl.org/) 之间反复横跳，最后写了篇 [WDL 学习笔记](/posts/WDL)，又顺手测了一圈 [Cromwell GUI](/posts/Cromwell-GUI)。当时最大的体感就两个字：太重。后来做 [贻鉴（YiJian）](/posts/Yijian) 和 [SchemaBio SaaS](https://yijian.schema-bio.com/)，起手其实先用的 Nextflow，结果被 Groovy DSL2 的各种隐式写法折磨得够呛，今年 4 月底干脆拍板[全面迁移到 WDL](/schema-progress/move2wdl)，底层选了轻量的 [miniwdl](https://github.com/chanzuckerberg/miniwdl) 跑生产（顺手还做了个可视化编辑器 [ShowMeWDL](/posts/ShowMeWDL)）。

今年生信工具圈有个很明显的趋势——Rust 正在把老牌工具挨个重写一遍。前阵子聊过的 [fastVEP](/posts/fastVEP)、[miniBWA](/posts/minibwa)，还有我自己重写的几个小工具，都在往单二进制、零外部依赖和更低内存开销的方向卷。WDL 执行引擎这边也不例外，St. Jude Rust Labs 掏出了用 Rust 写的 [Sprocket](https://github.com/stjude-rust-labs/sprocket)。

话先说在前面：目前 SchemaBio 线上 SaaS 和开源自部署套件用 `miniwdl` 跑得好好的，写这篇不是因为现有体系出问题了要连夜替换，而是想站在已经跑通的生产架构视角，把 Cromwell、miniwdl 和 Sprocket 这三条技术路线彻底拆开对比一遍——看清各自踩在什么生态位上，也顺便盘一盘 Sprocket 到底值不值得在后续纳入我们的演进路线。

---

## 三条完全不同的技术路线

### Cromwell：把整个调度管理中心都包圆了

[Cromwell](https://github.com/broadinstitute/cromwell) 由 Broad Institute 开发，主力语言是 Scala，跑在 JVM 上。作为 WDL 生态里资历最老的项目，它也是 Terra 等大型生信云平台背后的主力引擎。

在[运行模式](https://cromwell.readthedocs.io/en/latest/Modes/)上，Cromwell 给了 `run` 和 `server` 两条路：前者命令行跑完单条流程就退出；后者则是以常驻服务形态存在，一口气接收并调度多个工作流，提供 REST API 查状态和元数据，还能通过[各类执行后端](https://cromwell.readthedocs.io/en/stable/backends/Backends/)把任务甩给本地节点、传统 HPC 集群或者云厂商服务，配合数据库做到服务重启后的任务恢复。

说白了，Cromwell 的真正价值不只是“能跑 WDL”，而是**围绕工作流搭了一整套中心化的任务管理基础设施**。如果你的团队从零起步、手里还没有自己的调度系统和状态库，直接上 Cromwell 能省掉大量轮子；反过来，如果你的上层平台已经自己接管了云资源分配、队列管理和状态追踪，Cromwell 这套大而全的体系不仅显得配置繁琐，功能上还会和现有控制面打架。

### miniwdl：老老实实只当一个 Runner

[miniwdl](https://github.com/chanzuckerberg/miniwdl) 用 Python 写成，[官方文档](https://miniwdl.readthedocs.io/en/latest/)给它的定位非常克制：就是一个本地 WDL Runner 加开发工具包。通过 `pip` 装好之后，把 WDL 脚本、输入 JSON 和计算环境备齐就能直接开跑；默认调度器会按宿主机的 CPU 和内存配额并发拉起容器里的任务，有需要也可以参照 [Runner Reference](https://miniwdl.readthedocs.io/en/latest/runner_reference.html) 通过插件接其他容器运行时或远程后端。

很多人刚看时会觉得“miniwdl 没有原生常驻 Server 和 Web 接口”是个短板，但放到云原生架构里，这反而是个优点。当实例拉起、节点销毁和任务排队本来就交给外层平台管时，计算节点里那层工作流引擎的职责边界越干净越好——它不用替整个平台操心调度，只要把当前机器上的这份流程老实跑完就行。这也是当初 SchemaBio 选择 `miniwdl` 跑 [schema-germline](https://github.com/SchemaBio/schema-germline) 流程的核心原因。

### Sprocket：用 Rust 攒出来的现代 WDL 工具链

[Sprocket](https://sprocket.bio/) 是 St. Jude Rust Labs 用 Rust 开发的 WDL 引擎与工具套件。如果只看项目简介，很容易把它理解成“Rust 版 miniwdl”或者“轻量版 Cromwell”，但看下来其实两者都不太像——它更像一套围绕 WDL 打造的现代开发加执行工具链，把静态分析、代码格式化、Lint、输入模板校验、LSP 编辑器支持和文档生成全收进了一个二进制里。

在执行层面，Sprocket 的[执行模型（Execution Model）](https://sprocket.bio/concepts/execution-model)同样把工作流编排和具体任务执行拆开了：引擎内部负责解析 WDL 与管理依赖图，就绪的 task 再交由选定的后端去跑，底层任务执行能力也在和同门 Rust 组件 [Crankshaft](https://stjude-rust-labs.github.io/crankshaft/guide/introduction) 协同推进。目前既可以直接走 CLI 独立运行，也在同步开发服务化模式。

---

## 核心能力摊开对比

下面这张表基于截至 2026 年 12 月 10 日各项目公开的文档与发行说明整理（不同版本、后端和插件之间会有能力差异）：

| 对比维度 | Cromwell | miniwdl | Sprocket |
| --- | --- | --- | --- |
| 主要开发语言 | Scala / JVM | Python | Rust |
| 核心定位 | 工作流执行与集中式管理 | 本地 Runner 与开发工具 | 执行引擎与现代开发工具链 |
| CLI 独立执行 | 支持 | 支持 | 支持 |
| 原生常驻服务 | 成熟的 Server 模式 | 无同类内置服务 | 提供实验性 Server 模式（[REST API](https://sprocket.bio/reference/rest-api)） |
| WDL 版本支持 | 1.1（[Cromwell 92 发行说明](https://github.com/broadinstitute/cromwell/releases/tag/92)） | 1.2 | 1.4（[OpenWDL 生态列表](https://openwdl.org/docs/start/ecosystem/)） |
| 本地容器执行 | 支持 | 支持 | 支持，默认 Docker 后端 |
| HPC 后端 | 多种集群调度系统 | 通过插件扩展 | [Slurm、LSF + Apptainer](https://sprocket.bio/reference/backends/overview)，仍属实验性 |
| 云端任务后端 | AWS Batch、Google Cloud 等 | 部分通过插件实现 | 原生支持 [GA4GH TES](https://sprocket.bio/reference/backends/overview) |
| Call Caching | 支持 | 支持 | 支持 |
| 执行记录 | 数据库、元数据 API 与执行目录 | 运行目录、日志及 JSON 文件 | SQLite、运行目录及查询接口（[Provenance](https://sprocket.bio/concepts/provenance)） |
| 开发工具 | `womtool` 等 | Python API、CLI 检查工具 | Lint、格式化、LSP、输入验证及文档生成 |
| 部署复杂度 | 相对较高 | 相对较低 | 原生二进制部署相对直接 |
| 项目成熟度 | 长期生产应用积累 | 成熟的轻量执行方案 | 快速迭代中的新兴项目（[Releases](https://github.com/stjude-rust-labs/sprocket/releases)） |

对比归对比，有两个坑在实际评估时必须提前踩明白：

1. **WDL 版本号对得上，不代表流程能无修改直接迁移。** 哪怕对照 [OpenWDL 语言规范](https://github.com/openwdl/wdl) 写了同样的版本声明，不同引擎对 `runtime` 资源参数的解释、文件本地化方式、目录挂载路径以及缓存判定规则都存在细节差异。就像 Sprocket 官方的[迁移指南](https://sprocket.bio/guides/migrating)所提醒的，跨引擎必须拿真实流程和输出产物跑一致性测试，不能只看版本号表。
2. **CLI 的成熟度不等于 Server API 的成熟度。** Sprocket 虽然是同一套内核同时支撑 CLI 和 HTTP 服务，但实验性的 REST API 目前还在演进，评估生产可用性时一定要按实际调用方式分开看。

---

## 架构边界：平台到底需要 Runner，还是 Scheduler？

评估工作流引擎时，很多人一上来就对比特性清单，但最先该问的其实是：**我到底指望它帮我干哪几层的活？**

把一个云端生信平台拆开，通常逃不出下面三层边界：

| 层次 | 主要职责 |
| --- | --- |
| 平台控制面 | 用户任务管理、云资源分配、业务状态机与计费 |
| 工作流执行层 | WDL 解析、依赖分析、任务调度与执行 |
| 可观测层 | 采集运行进度、任务状态、日志及失败诊断信息 |

Cromwell Server 试图把执行层、可观测层甚至一部分控制面能力全揽在自己手里；miniwdl 则非常干脆地缩在“单机/单实例工作流执行层”里，跨节点调度全扔给外部；Sprocket 虽然同时提供了本地 Runner 和实验性 Server，但并没有把使用者绑死在必须部署常驻服务上。

所以选型本质上取决于你自己的系统边界：缺整套平台底座，Cromwell 能帮你快速兜底；如果控制面早就自建好了，选一个职责纯粹的轻量 Runner 反而更顺手。

### SchemaBio 现在的实际做法

在 SchemaBio（以及开源版 [Octopus](https://github.com/SchemaBio/Octopus) + [Sepiida](https://github.com/SchemaBio/Sepiida) 组合）的架构里，用户在入口节点提交分析任务后，控制面会按任务动态拉起一台独立的云端计算实例去跑流程。入口节点挂着 `Sepiida Server`，计算实例里预置 `miniwdl` 和 `Sepiida Agent`——任务跑起来后，Agent 定时抓取本地执行进度并主动心跳上报给入口节点：

```mermaid
flowchart TB
    U[用户] --> P
    subgraph Entry[用户入口节点]
        P[SchemaBio SaaS]
        S[Sepiida Server]
    end
    P -->|启动计算实例| W
    subgraph Worker[独立云端计算实例]
        W[miniwdl]
        A[Sepiida Agent]
        W --> T[WDL Tasks]
        W -.->|执行状态与进度| A
    end
    A -.->|持续汇报| S
```

这一套“控制反转”设计跑通之后，每个样本的分析都在独占的临时环境里完成。底层的 WDL 引擎既不需要管整个 SaaS 的算力调度，也不用作为一个跨租户常驻服务去扛并发；[Sepiida](https://github.com/SchemaBio/Sepiida) 也不是替代 Runner 的新调度器，它只负责把节点内的执行细节翻译并回传给平台。职责拆干净了，底层引擎才有了可替换的空间。

---

## 性能账：Rust 写引擎，生信流程就能起飞吗？

聊到 Rust 重写，最容易产生的直觉就是“肯定比 Python / JVM 快得多”。单二进制零依赖、启动快、内存底噪低，这些工程特性放到高频调用场景下确实很香，但生信分析必须把两笔账分开算：**工作流引擎自身的性能，远远不等于整条生信流程的总耗时。**

拿一条常规 WES 流程来说，绝大部分时间都花在序列比对、变异检测、压缩建索引、数据库注释以及磁盘和网络 I/O 上。单算子跑满半小时、一小时的背景下，哪怕引擎本身少吃几十 MB 内存、调度间隙省下几百毫秒，端到端跑完也几乎感知不到差距。

真正能把执行引擎性能差异拉出来的，通常是这几类场景：

- 动辄几百上千个、单次只跑几秒到十几秒的短任务；
- 大规模 `scatter` 并发加上多层嵌套子工作流；
- 高频拉起、跑完即退的短生命周期独立工作流；
- 大量文件本地化、校验和计算及高频缓存查询；
- 任务依赖图极其复杂、对并发调度间隙敏感的场景。

真要做严谨对比，得在完全一致的硬件规格、容器镜像、输入数据、WDL 脚本和缓存条件下，拆开记录冷启动延迟、引擎峰值内存、CPU 底噪、任务间调度间隔和端到端耗时——**尤其要把冷启动和热缓存分开测**，别把拉取 Docker 镜像或宿主机 Page Cache 的差异错算到引擎头上。本文没有做三者同条件的实测基准，语言选型本身不能代替跑分结论。

---

## Call Caching 和断点恢复，别混为一谈

三个引擎都支持 Call Caching，也就是同样定义和输入已经成功跑过的 task，下次直接复用产物不重算，但落地的元数据管理方式各有差异：

- **Cromwell**：靠外部数据库管缓存元数据，提供多种文件指纹策略，细节见 [Call Caching 文档](https://cromwell.readthedocs.io/en/stable/cromwell_features/CallCaching/)。
- **miniwdl**：根据 WDL 定义和输入计算缓存键，把记录存在本地文件系统里，并在复用前校验关联文件是否变动。
- **Sprocket**：把缓存校验强度细分成了多层，支持只看元数据、局部内容哈希或完整内容哈希等不同策略。

这里面生信领域有个躲不开的权衡：FASTQ、BAM 和 CRAM 动辄几 GB 甚至几十 GB，全量内容哈希固然能把数据校验锁得最死，但磁盘读 I/O 也会实打实翻倍。真要保证生产结果可追溯，单靠引擎缓存不够，还得把不可变输入、版本化参考数据库和固定 digest 的容器镜像一起捆住。

更关键的一点是：**Call Caching 和“运行中任务断点续跑”完全是两码事。**

缓存解决的是“以前成功过的步骤不再重跑”；而服务挂掉或重启后重新接管还在跑一半的作业，涉及的是后端作业 ID 追踪、状态持久化与重连能力。Cromwell 在这方面做过[服务重启与执行重连](https://cromwell.readthedocs.io/en/stable/execution/ExecutionTwists/)的设计（实际成不成功也高度依赖后端支持），但千万别看到 miniwdl 或 Sprocket 支持 Call Caching，就顺理成章以为它们也有等价的运行中重连能力。尤其在 SchemaBio 这种“按任务拉实例、跑完就销毁”的模型下，实例一旦没了本地缓存也跟着没了，跨实例恢复首先取决于外层存储挂载与持久化方案，引擎自己兜不住。

---

## 可观测性：如果要把 Sprocket 接进 Sepiida

对于 SchemaBio 来说，将来评估 Sprocket 能不能上生产，最卡脖子的不是它能不能跑通 WDL，而是 [Sepiida](https://github.com/SchemaBio/Sepiida) 能不能稳稳采集到它的运行状态。

`miniwdl` 和 `Sprocket` 的内部元数据落盘方式不太一样：前者主要靠运行目录、任务日志和 JSON 文件；后者则维护了一套 SQLite 执行库（`sprocket.db`）、运行目录、任务尝试记录以及查询接口。表面看有 SQLite 数据库似乎更容易查，但 Sprocket 在 [Provenance Tracking 文档](https://sprocket.bio/concepts/provenance) 里把丑话说在了前头——内部数据库 Schema 和目录布局**不保证跨版本兼容，随时可能随迭代改动**。所以就算今天直接连上去查表或者扫目录能跑通，也绝对不能把这些内部实现当作稳定公共协议写死在监控代码里。

从 `Sepiida` 的统一接入需求看，不管底层跑的是哪个引擎，最终都需要抽出一套干净的语义：

| 信息 | 集成时需要考虑的问题 |
| --- | --- |
| Workflow 状态 | 如何准确区分启动、运行、成功、失败与取消 |
| Task 标识 | 如何区分并唯一标识子工作流、`scatter` 实例与任务别名 |
| Task 状态 | 如何区分等待、运行中、缓存命中及终态 |
| 重试信息 | 如何把同一次逻辑任务的多轮重试关联起来 |
| 日志与错误 | 失败时如何快速定位出错阶段并抓出诊断日志 |
| 分析进度 | 如何处理动态展开的任务与尚未确定的任务总数 |
| 最终输出 | 如何稳定拿到产物路径与流程结束信号 |

其中进度计算最容易踩坑：**千万别直接拿“已完成任务数 / 当前已发现任务数”当整体百分比。** WDL 里的动态 `scatter`、`if` 条件分支和子工作流都会导致总任务数在运行中途不断变化，状态上报协议本身就得兼容“任务总量暂未确定”的状态。

如果未来要把 Sprocket 纳进来，最稳妥的演进路线是在 `Sepiida Agent` 内部把不同引擎的状态解析各自适配掉，对外继续走同一套汇报协议，这样上层业务和前端感知不到底层切换：

```mermaid
flowchart LR
    M[miniwdl] --> MA[miniwdl 状态解析]
    R[Sprocket] --> RA[Sprocket 状态解析]
    subgraph Agent[Sepiida Agent：潜在演进方向]
        MA --> N[统一任务状态模型]
        RA --> N
    end
    N -->|统一汇报协议| S[Sepiida Server]
    S --> P[SchemaBio SaaS]
```

说明一下，这只是架构层面的潜在演进方向，目前代码里还没有上线 Sprocket 适配器。至于将来具体走官方查询 CLI、结构化事件还是版本化的目录解析，还得看 Sprocket 后续公开接口的稳定程度。

---

## 引擎先不动，开发工具链其实可以先用起来

抛开生产 Runner 不谈，Sprocket 现阶段最香的地方反而是它的**研发工具链整合度**。

日常维护几十个 task 的 WDL 流水线时，拼写错误、参数类型对不上、少传输入字段这类低级问题，如果能在本地写代码阶段甚至 CI 里直接拦下来，比丢到云上跑了十分钟才报错省心得多。以前用 Cromwell 得配 `womtool`，用 `miniwdl` 有 `miniwdl check` 和 Python 解析库（我在做 [ShowMeWDL](/posts/ShowMeWDL) 时甚至不得不用 TypeScript 自己搓了个子集 parser）；而 Sprocket 直接把静态检查、Lint、统一格式化、输入模板生成和编辑器 LSP 全集成在同一个原生二进制里，还持续追着新版 WDL 规范迭代。

重点在于：**引入工具链和替换生产引擎是两件可以彻底解耦的事。** 只要你的 WDL 语法版本继续守住对生产环境 `miniwdl` 的兼容性，今天就可以先把 Sprocket 放进研发环境和 GitHub Actions 里做静态检查、格式化和编辑器提示，而不用急着动线上跑业务的 Runner。

---

## 渐进演进，不搞拍脑袋大迁移

回头看我评价 [fastVEP](/posts/fastVEP) 和 [miniBWA](/posts/minibwa) 时的态度其实一脉相承：技术方向再漂亮，**现阶段也不会为了换 Rust 而强行推翻线上稳定的工具**。对 SchemaBio 而言，考察 Sprocket 的焦点不是它能不能取代 Cromwell 的大而全生态，而是它能不能作为一个更轻、更稳、更省资源的 WDL Runner，在现有的 `Octopus + Sepiida` 体系里拿出可验证的收益。

如果后续真的打算推进验证，基本会按这六步走：

1. **兼容性验证**：拿现有的 `schema-germline` WDL 和测试数据直接跑，核对语言语义、资源声明和任务依赖行为。
2. **结果一致性验证**：对比产出的 VCF、BAM 和质控表，分清楚哪些是时间戳/顺序造成的字节级差异，哪些才是影响分析结论的语义差异。
3. **异常场景验证**：覆盖任务报错、自动重试、手动取消、进程意外退出和云主机被抢占中断。
4. **Sepiida 兼容验证**：跑通状态采集、重试关联和日志抓取，确保上层平台不耦合引擎内部细节。
5. **真实端到端压测**：拿完整样本跑全流程对比整体耗时与资源开销，而不是只看引擎空载跑分。
6. **受控灰度引入**：在独立计算镜像或限定分析场景里试跑，随时保留切回 `miniwdl` 的退路。

既然 SchemaBio 的计算节点本身就是按任务临时启动、跟着计算镜像一起分发的，底层 WDL Runner 完全可以和比对软件、变异检测工具和注释库一样，作为一个独立基础组件跟着镜像版本平滑升级，没必要搞“全平台一刀切”的大迁移。

---

## 写在最后

Cromwell、miniwdl 和 Sprocket 并不是简单的“后浪拍死前浪”，而是代表了 WDL 生态里的三种取舍：Cromwell 扛起了一整套集中式管理与海量后端调度；miniwdl 守住了轻量 Runner 和 Python 生态的清晰边界；Sprocket 则用 Rust 加上一体化的现代开发工具链，把 WDL 引擎推向了下一个阶段。

对于已经把控制面和状态汇报层独立出来的平台来说，工作流引擎不必成为整个架构的中心——老老实实把分配给它的流程跑稳、把状态吐干净就够了。SchemaBio 目前依然会稳稳跑在 `miniwdl` 上，同时继续跟着 Sprocket 的版本演进做验证。

说到底，今天选了哪个引擎只是当前解；真正值钱的，是当明天出现更好的轮子时，你的架构有没有能力以可控的成本安全地换上去。

>注：文中特性对比基于截至 2026-12-10 各项目公开文档与发行说明，未包含三种引擎的同条件独立实测跑分。

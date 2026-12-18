---
title: 贻鉴又改架构了，这次自托管只要拉起 3 个服务
tags: default
---

上一篇还在建议大家把贻鉴的部署交给 Agent 去折腾。这段时间 YiJian 改动很大，回头再看上一篇，里面提到的 Octopus，现在已经不用单独部署了。

获客依然是个问题。不过，客户少（无）也有一个巨大的好处，**我可以放心做破坏性升级。**

假如现在已经有十几家客户在自己的内网里部署了贻鉴，光是想想怎么帮他们把旧环境一套套迁到新架构上，我大概就要犹豫一下了。现在倒好，主要需要说服自己。

## 拉起一个贻鉴，要拉起多少个服务？

以前我自己部署 SaaS，要拉起 YiJian、Octopus、Squid、Cuttlefish、PostgreSQL、Sepiida-Server、Nginx 等 **7 个服务**。自托管用户省去了一部分，仍然要拉起 YiJian、Octopus、PostgreSQL 和 Sepiida-Server 这 **4 个服务**。

这次调整完，两边的部署清单都短了。

| 部署方式 | 现在需要拉起的服务 | 服务数变化 |
| --- | --- | --- |
| 自托管 | YiJian + PostgreSQL + Sepiida-Server | 4 → 3 |
| SaaS | YiJian + PostgreSQL + Sepiida-Server + Cuttlefish | 7 → 4 |

现在要跟人解释这两套环境的区别就容易多了。把自托管那一套拉起来，再加一个 Cuttlefish，SaaS 这边要拉的服务就齐了。

对自托管用户来说，少了一个 Octopus。对我来说，以后再改部署文档，至少可以少写一节。上一篇还在琢磨怎么让 Agent 帮大家把服务拉起来，这次干脆让它少拉一个。

接下来还是得想办法获客。毕竟，能放心做破坏性升级这个优势，我也不想一直保有。

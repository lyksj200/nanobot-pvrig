# nanobot-pvrig

**[在线演示｜在浏览器中运行两轮筛选](https://lyksj200.github.io/nanobot-pvrig/)**

无需登录或安装软件。打开网页后点击「运行两轮筛选」，再切换三种模拟场景，比较程序如何选择下一轮的结合位置。

nanobot 参加 2026 上海国际计算生物学创新大赛抗体赛道的两轮设计演示。

首轮用 BoltzGen 生成候选，借助 AlphaFold 3（AF3）检查结合姿态，再结合 Rosetta 物理评分和界面质量排序。次轮从实验反馈出发，比较保留原方向和探索新摆位两条路线。

**这个 CPU 演示使用合成数据。** 模型预测、物理评分和实验反馈都是模拟值，程序在本机完成去重、筛选、排序和父本追踪。无需模型权重或比赛数据。

## 快速运行

在仓库根目录使用 Python 3.10 或更高版本。唯一的第三方依赖是 NumPy。

```bash
python3 -m pip install -r requirements.txt
python3 design_cycle.py
```

默认先运行首轮，再用首轮推荐的样本名和模拟反馈进入次轮的 `shift` 场景。两轮也可以拆开看。

| 命令 | 展示内容 |
| --- | --- |
| `python3 design_cycle.py --round first` | 只看首轮各项检查和综合分 |
| `python3 design_cycle.py --round second` | 从内置示例 `seed` 开始次轮 |
| `python3 design_cycle.py --scenario all` | 首轮运行一次，再比较次轮三种场景 |

## 首轮怎样读懂筛选结果

- **BoltzGen** 提供初始设计。示例用匿名编号代替真实序列，重复的记录只保留一份。
- **AF3** 复核抗体的位置。示例表中的偏差表示预测与原设计相差多远。
- **Rosetta** 提供物理检查和界面能。表格中的短横线表示上一项没有通过，因此没有下一项的读数。
- **综合排序** 在通过检查的记录里比较置信度、物理质量和界面质量。三项分数的权重依次为 40%、40%、20%。

例如，模拟样本 `toy-A` 的置信度分更高，但 `toy-D` 的物理质量分更高，综合分为 88，排在 `toy-A` 的 79 分之前。程序给首选样本附上模拟反馈“能结合，竞争不足”。次轮使用独立的合成几何点，不传递真实结构。

## 次轮怎样比较三种场景

| 次轮参数 | 两次模拟预测 | 程序的选择 |
| --- | --- | --- |
| `--scenario shift` | 都偏离原位，但彼此接近 | 把两次预测共同指向的位置作为新线索，重新搜索 |
| `--scenario split` | 向不同方向偏离 | 回到起始位置，比较附近的其他摆法 |
| `--scenario keep` | 都接近原位，模拟物理检查也通过 | 沿用已有骨架，选择下一轮父本 |

例如，默认场景中，第一个子代的两份预测分别偏离设计位置 2.65 Å 和 2.40 Å，彼此只差 0.25 Å。程序保留这条线索，原来的子代仍然落选。这里的数值都是演示数据。

## 两轮流程如何衔接

**摆位**是整条抗体相对受体的位置和方向。**骨架**是抗体主链的形状。直接接触受体的几段环称为识别环（CDR）。同一个摆位可以对应不同的识别环形状。

```mermaid
flowchart TD
    gen["BoltzGen 初始设计与去重"] --> af["AF3 姿态复核"]
    af --> phys["Rosetta 物理评分与识别环检查"]
    phys --> order["首轮综合排序"]
    order --> start["模拟实验反馈"]
    start --> a["A 保留原摆位"]
    start --> b["B 小批试验"]
    b --> keep{"能复现原摆位吗？"}
    keep -->|能| current["沿用已有骨架"]
    keep -->|不能| agree{"两份预测彼此接近吗？"}
    agree -->|接近| hint["从预测提示的位置搜索"]
    agree -->|分散| origin["从原位置重新搜索"]
    hint --> loop["比较摆位并重建识别环"]
    origin --> loop
    a --> review["设计与复核"]
    current --> review
    loop --> review
    review --> parent["选择父本，保存序列和微调后的结构"]
    parent -->|下一轮| review
    review --> rank["合并两路结果，按质量和多样性排序"]
```

### 1. 从首轮结果确定方向

抗体能结合受体，但竞争不足，下一轮保留原来的结合方向，还是换个位置试试？A 路线保留原方向，调整接触处的序列。B 路线先做小批试验，再决定是否重新搜索摆位。

### 2. 判断一种摆位是否值得保留

比较两份复合物结构时，先把受体叠合，再看抗体偏离多远。程序分别比较每份预测和原设计，也比较两份预测彼此的差异。新位置要经过独立检查，才能成为后续设计的起点。

### 3. 选择下一轮父本

程序检查固定位置和重复记录，汇总两份预测及模拟物理检查的结果。选择父本时优先照顾本批使用较少的来源，再比较同一来源下的差异。下一轮继承所选子代的整数标签与微调后的坐标。

### 4. 读懂推荐表

两条路线共用一套排序逻辑。先比较质量分，再考虑相似候选和同一父本的代表性。表中“直接父本”指上一代，“骨架来源”指这一支最初使用的骨架。例如默认场景中，`loop-template/BoltzIF/BoltzIF` 的直接父本是 `loop-template/BoltzIF`，骨架来源仍是 `loop-template`。

## 阅读代码

| 文件 | 可以从哪里看起 |
| --- | --- |
| [design_cycle.py](design_cycle.py) | 首轮看 `first_round_demo()` 和 `initial_order()`。次轮看 `demo()`、`search_after_pilot()`、`choose_parents()` 和 `final_order()` |
| [pose_search.py](pose_search.py) | `align_antigen()` 负责对齐，`pose_error()` 比较位置差异，`rank_placements()` 比较摆位 |
| [tests/test_demo.py](tests/test_demo.py) | 检查首轮排序、两轮衔接、次轮分支和参数错误 |

```bash
python3 -m unittest discover -s tests -v
```

## 项目来源与许可

比赛中使用过的工具包括 [BoltzGen / BoltzIF](https://github.com/HannesStark/boltzgen)、[RFdiffusion3](https://github.com/RosettaCommons/foundry)、[ProteinMPNN](https://github.com/dauparas/ProteinMPNN)、[AlphaFold 3](https://github.com/google-deepmind/alphafold3)、[ESMFold2](https://github.com/Biohub/esm) 和 [Rosetta](https://github.com/RosettaCommons/rosetta)。演示输出中的模型名用于区分模拟结果的来源。

本仓库代码采用 [Apache License 2.0](LICENSE)。外部工具和模型权重遵循各自的许可。

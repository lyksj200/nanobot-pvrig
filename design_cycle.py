# SPDX-License-Identifier: Apache-2.0
"""迭代流程和演示入口。demo 使用合成输入和模拟返回值，在 CPU 上运行。"""

from collections import Counter
from dataclasses import dataclass, replace
from math import isfinite

import numpy as np

from pose_search import (
    Chain, InterfaceRules, Pose, align_antigen, contacts, interface_score,
    local_placements, pose_error, rank_placements,
)


@dataclass(frozen=True, eq=False)
class Template:
    name: str
    route: str
    pose: Pose
    residues: tuple                   # 调用方私有的抗体残基标记
    loops: tuple                      # 各识别环的位置，链内编号从 1 开始
    mutable: frozenset
    protected: frozenset              # 结构二硫键等受保护位置
    founder: str                      # 最初选用的骨架

    def __post_init__(self):
        sites = set(range(1, len(self.residues) + 1))
        loops = set().union(*self.loops)
        if (len(self.loops) != 3 or not all(self.loops)
                or sum(map(len, self.loops)) != len(loops)
                or len(self.pose.antibody.ca) != len(sites) or not self.protected <= sites
                or not loops <= sites or not self.mutable <= loops - self.protected):
            raise ValueError("抗体长度、识别环编号或可变位置不一致")

    @property
    def fixed(self):
        return set(range(1, len(self.residues) + 1)) - self.mutable


def contact_mask(pose, loops, protected, per_loop):
    """沿用已有姿态时，每个识别环选最靠近抗原的可变位置。"""
    if per_loop < 1:
        raise ValueError("每个环至少指定一个可变位置名额")
    chosen = set()
    for loop in loops:
        distances = []
        for site in set(loop) - protected:
            atoms = pose.antibody.heavy[pose.antibody.site == site]
            if not len(atoms):
                raise ValueError(f"位置 {site} 缺少重原子")
            delta = atoms[:, None] - pose.antigen.heavy[None, :]
            distances.append((np.einsum("ijk,ijk->ij", delta, delta).min(), site))
        chosen.update(site for _, site in sorted(distances)[:per_loop])
    return frozenset(chosen)


@dataclass(frozen=True, eq=False)
class Backbone:
    name: str
    pose: Pose
    residues: tuple
    chain_continuous: bool
    framework_preserved: bool
    disulfides_preserved: bool


def matches_template(template, residues):
    return (len(residues) == len(template.residues)
            and all(residues[i - 1] == template.residues[i - 1] for i in template.fixed))


def build_backbones(seed, placement, builders, *, epitope, core, rules):
    """每个生成器接收相同的摆位、识别环和固定区，返回 Backbone 对象。"""
    cdr = set().union(*seed.loops)
    request = replace(seed, route="B", pose=placement, mutable=frozenset(cdr - seed.protected))
    for build in builders:
        for backbone in build(request):
            if not (backbone.chain_continuous and backbone.framework_preserved
                    and backbone.disulfides_preserved and matches_template(request, backbone.residues)):
                continue
            pairs, clashes = contacts(backbone.pose, rules)
            if interface_score(pairs, clashes, epitope, core, cdr, rules) is not None:
                yield replace(request, name=backbone.name, founder=backbone.name,
                              pose=backbone.pose, residues=backbone.residues)


@dataclass(frozen=True, eq=False)
class Design:
    name: str
    residues: tuple
    pose: Pose                         # 此子代自己的设计坐标


@dataclass(frozen=True, eq=False)
class Fold:
    pose: Pose
    confidence_pass: bool = True       # 对应模型的上游置信度检查
    iptm: float = float("nan")         # AF3 的界面置信度
    chain_ptm: float = float("nan")


@dataclass(frozen=True, eq=False)
class Physics:
    relaxed: Pose                     # 子代设计经过松弛后的坐标
    passed: bool                      # 链几何、接触、碰撞、能量及固定区检查


@dataclass(frozen=True, eq=False)
class Review:
    parent: Template
    design: Design
    designer: str
    af3: Fold
    full: Fold
    af3_error: float
    full_error: float
    between_models: float
    physics: Physics | None

    @property
    def physical_pass(self):
        return self.physics is not None and self.physics.passed


def design_round(parents, sample, predict, relax, similarity, seen, *,
                 cutoff=2.0, identity_limit=0.8, designers=("ProteinMPNN", "BoltzIF")):
    """按相同父本和掩码采样；seen 在多轮间共享。返回预测、物理检查及过滤原因计数。"""
    reviews, rejected = [], Counter()
    parents = tuple(parents)
    seen.update(tuple(parent.residues) for parent in parents)
    for parent in parents:
        for model in designers:
            for design in sample(model, parent):
                key = tuple(design.residues)
                if not matches_template(parent, key):
                    rejected["长度或固定区改变"] += 1
                    continue
                if key in seen:
                    rejected["历史或同批重复"] += 1
                    continue
                identities = tuple(similarity(design, parent.loops))
                if len(identities) != len(parent.loops) or not all(0 <= x < identity_limit for x in identities):
                    rejected["识别环相似度未通过"] += 1
                    continue
                af3, full = (predict(name, design) for name in ("AF3", "ESMFold2"))
                e1, e2 = pose_error(design.pose, af3.pose), pose_error(design.pose, full.pose)
                agreement = pose_error(af3.pose, full.pose)
                physics = relax(design) if af3.confidence_pass and e1 < cutoff else None
                reviews.append(Review(parent, design, model, af3, full, e1, e2, agreement, physics))
                seen.add(key)
    return reviews, rejected


def pilot_feedback(reviews, cutoff=2.0):
    """分别返回有物理支持的子代、双模型支持的子代和可重新试验的替代摆位。"""
    physical = [r for r in reviews if r.physical_pass]
    supported = [r for r in physical if r.full.confidence_pass and r.full_error < cutoff]
    alternate = [r for r in reviews if r.af3.confidence_pass and r.full.confidence_pass
                 and r.af3_error >= cutoff and r.full_error >= cutoff and r.between_models < cutoff]
    return physical, supported, alternate


def search_after_pilot(seed, reviews, propose, tried, *, epitope, core, rules,
                       min_shift, max_overlap, cutoff=2.0):
    """复核一次摆位试验，并返回下一次可测试的摆位；扩展规模由调用方决定。"""
    if not reviews:
        return "等待有效的小批预测", []
    physical, supported, alternatives = pilot_feedback(reviews, cutoff)
    if supported:
        return "在当前骨架继续采样", []
    if physical and not alternatives:
        return "保留骨架，补做小批复核", []

    cdr = set().union(*seed.loops)
    starts = []
    for r in alternatives:
        hint = align_antigen(seed.pose, r.af3.pose)
        starts.append((r.design.name, hint))
    if not starts:
        starts.append((seed.name, seed.pose))

    def hypotheses():
        for name, center in starts:
            yield (name, "预测摆位"), center
            for transform, pose in propose(center):
                yield (name, transform), pose

    ranked = rank_placements(seed.pose, hypotheses(), tried, epitope=epitope, core=core,
                             cdr=cdr, fixed_sites=seed.fixed - cdr, rules=rules,
                             min_shift=min_shift, max_overlap=max_overlap)
    return ("沿预测提示搜索" if alternatives else "改变局部摆位"), ranked


def choose_parents(supported, previously_used, *, routes=("A", "B"), cycles=1):
    """优先覆盖本批少用的来源，同来源内观察识别环与已用父本的最小差异。"""
    selected, counts = [], Counter()
    used = {r.design.name for r in previously_used}
    for _ in range(cycles):
        for route in routes:
            options = [r for r in supported if r.parent.route == route and r.design.name not in used]
            if not options:
                continue

            def priority(r):
                source = r.parent.name
                sites = set().union(*r.parent.loops)
                related = [other for other in (*previously_used, *selected) if other.parent.name == source]
                nearest = min((sum(r.design.residues[i-1] != other.design.residues[i-1] for i in sites)
                               for other in related), default=len(sites))
                return counts[source], -nearest, r.full_error, r.af3_error, r.design.name

            winner = min(options, key=priority)
            selected.append(winner)
            counts[winner.parent.name] += 1
            used.add(winner.design.name)
    return selected


def next_template(review, cutoff=2.0):
    """原始骨架家系和可变区随代继承，结构与残基均取自入选子代。"""
    if not (review.physical_pass and review.af3.confidence_pass and review.full.confidence_pass
            and review.af3_error < cutoff and review.full_error < cutoff):
        raise ValueError("接续父本需要双模型姿态支持和通过物理检查的设计坐标")
    return replace(review.parent, name=review.design.name, residues=review.design.residues,
                   pose=review.physics.relaxed)


def weighted_score(parts, weights):
    if len(parts) != len(weights) or not all(isfinite(x) for x in parts):
        raise ValueError("质量分项不完整")
    return sum(p * w for p, w in zip(parts, weights)) / sum(weights)


INITIAL_WEIGHTS = (40, 40, 20)


def initial_order(candidates, cutoff=2.0):
    """初始设计按结构和识别环相似度筛选。三项质量分取自筛后池内的百分位。"""
    pool = [r for r in candidates if r["physical_pass"] and 0 <= r["pose_error"] < cutoff
            and len(r["cdr_identity"]) == 3 and all(0 <= v < .8 for v in r["cdr_identity"])]
    return sorted(pool, key=lambda r: (-weighted_score(r["quality_parts"], INITIAL_WEIGHTS),
                                       -r["iptm"], r["interface_energy"], r["name"]))


def edit_fraction(a, b):
    """全局编辑距离除以较长长度。替换、插入和删除各计一次。"""
    previous = list(range(len(b) + 1))
    for i, x in enumerate(a, 1):
        current = [i]
        for j, y in enumerate(b, 1):
            current.append(min(previous[j] + 1, current[-1] + 1, previous[j-1] + (x != y)))
        previous = current
    return previous[-1] / max(1, len(a), len(b))


def cluster_similar(pool):
    """按全长或识别环相似性连边，用连通分量表示相似群。"""
    roots = list(range(len(pool)))
    def root(i):
        while roots[i] != i:
            roots[i] = roots[roots[i]]
            i = roots[i]
        return i

    loops = [tuple(r.design.residues[i-1] for loop in r.parent.loops for i in loop) for r in pool]
    for i, r in enumerate(pool):
        for j, other in enumerate(pool[:i]):
            if root(i) == root(j):
                continue
            same_length = len(r.parent.loops[-1]) == len(other.parent.loops[-1])
            if ((same_length and edit_fraction(loops[i], loops[j]) <= .10)
                    or edit_fraction(r.design.residues, other.design.residues) <= .05):
                roots[root(i)] = root(j)
    return {r.design.name: root(i) for i, r in enumerate(pool)}


def final_order(reviews, quality_parts, *, cutoff=2.0, iptm=0.8, chain_ptm=0.8):
    """五项分数由合格池内的百分位得到。逐个选择并调整同群、同直接父本的优先级。"""
    _, pool, _ = pilot_feedback(reviews, cutoff)
    pool = [r for r in pool if r.af3_error < cutoff and r.af3.iptm > iptm and r.af3.chain_ptm >= chain_ptm]
    similarity_groups = cluster_similar(pool)
    scores = {r.design.name: weighted_score(quality_parts[r.design.name], (35, 20, 20, 20, 5)) for r in pool}
    group_count, parent_count = Counter(), Counter()
    result = []
    while pool:
        def priority(r):
            name = r.design.name
            score = scores[name]
            adjusted = score - 5 * group_count[similarity_groups[name]] - parent_count[r.parent.name]
            return -adjusted, -score, -r.af3.iptm, r.full_error, name

        winner = min(pool, key=priority)
        result.append(winner)
        group_count[similarity_groups[winner.design.name]] += 1
        parent_count[winner.parent.name] += 1
        pool.remove(winner)
    return result


# 以下只使用合成数据。首轮用固定的模拟记录，次轮用几何点和整数标签。
def first_round_demo():
    """用虚构的阶段记录展示首轮，返回获得模拟实验反馈的样本名。"""
    print("=== nanobot · 首轮（模拟） ===")
    # 每行是一条虚构记录，最后一列是预设的三项质量分，不是模型实测值。
    # 名称、重复标记、姿态偏差、物理检查、三段相似度、置信度、界面能、质量分。
    records = [
        ("toy-A", 1, 0.9, True,  (.4, .3, .5), .88, -8, (95, 65, 75)),
        ("toy-B", 2, 3.1, None,  None,          .76, None, None),
        ("toy-C", 3, 1.2, False, None,          .86, -3, None),
        ("toy-D", 4, 0.7, True,  (.5, .5, .4), .85, -9, (85, 95, 80)),
        ("toy-E", 5, 1.1, True,  (.4, .9, .3), .84, -7, None),
        ("toy-F", 1, None, None, None,          None, None, None),
    ]
    print("1. BoltzGen 模拟输出 · 用匿名标记区分设计，重复记录只保留首次出现的一条。")
    unique = {}
    for row in records:
        unique.setdefault(row[1], row)
    print(f"   {len(records)} 条记录，去重后 {len(unique)} 条。")

    # None 表示前一阶段已停止，后续没有模拟读数。
    rows = [dict(name=name, pose_error=error, physical_pass=physical,
                 cdr_identity=identity or (), iptm=confidence,
                 interface_energy=energy, quality_parts=parts)
            for name, _, error, physical, identity, confidence, energy, parts in unique.values()]
    print("2. AF3 模拟复核 · 对比预测位置与设计位置。")
    print("3. Rosetta 模拟物理打分 · 读取界面能和物理检查结果，再核对识别环。")
    print("   样本     AF3 偏差    模拟界面能    结果")
    ordered = initial_order(rows)
    for row in rows:
        energy = row["interface_energy"]
        if row["physical_pass"] is None:
            status = "姿态未通过"
        elif not row["physical_pass"]:
            status = "物理检查未通过"
        elif row not in ordered:
            status = "相似性检查未通过"
        else:
            status = "进入排序"
        value = "—" if energy is None else f"{energy:.1f}"
        print(f'   {row["name"]}     {row["pose_error"]:.1f} Å      {value:>6}       {status}')

    print("4. 首轮推荐 · 置信度、物理质量、界面质量均为模拟分项。")
    for rank, row in enumerate(ordered, 1):
        parts = row["quality_parts"]
        score = weighted_score(parts, INITIAL_WEIGHTS)
        print(f'   {rank}. {row["name"]}    分项 {parts}    综合分 {score:.1f}')
    selected = ordered[0]["name"]
    print(f"模拟实验反馈 · {selected} 能结合，竞争不足。")
    return selected


SCENARIOS = ("shift", "split", "keep")


def demo(scenario="shift", seed_name="seed"):
    """几何点和整数标签构成的演示；回调提供虚构的模型返回值。"""
    # 两个数字分别是两次模拟预测沿 x 轴偏离设计位置的距离（Å）。
    pilot_offsets = {"shift": (2.65, 2.40), "split": (2.65, -2.40), "keep": (.15, -.10)}
    first_offset, second_offset = pilot_offsets[scenario]

    def points(xyz):
        return Chain(xyz, np.arange(1, len(xyz) + 1), xyz)

    grid = np.array([(x, y, 0.) for x in (0, 3, 6) for y in (0, 3, 6)])
    start = Pose(points(grid), points(grid[:6] + [0, 0, 3.5]))
    loops, protected = ((1, 2), (3, 4), (5,)), frozenset({6})
    seed = Template(seed_name, "A", start, tuple(range(6)), loops,
                    contact_mask(start, loops, protected, per_loop=1), protected, seed_name)
    rules = InterfaceRules(min_pairs=4, min_target=3, min_binder=3, min_epitope=2)
    epitope, core = {2, 3, 5, 6, 8}, {5}

    def trial_builder(request):
        # 在示例识别环上移动坐标，提供骨架生成器的返回格式。
        chain = request.pose.antibody
        offset = np.zeros_like(chain.ca)
        offset[np.array(sorted(request.mutable)) - 1, 2] = .15
        rebuilt = Chain(chain.heavy + offset[chain.site - 1], chain.site, chain.ca + offset)
        yield Backbone("loop-template", replace(request.pose, antibody=rebuilt),
                       request.residues, True, True, True)

    def sample(model, parent):
        residues = list(parent.residues)
        step = 10 if model == "ProteinMPNN" else 20
        residues[min(parent.mutable) - 1] += step
        if parent.name != "probe":
            residues[max(parent.mutable) - 1] += 7 if parent.route == "A" else 9
        yield Design(f"{parent.name}/{model}", tuple(residues), parent.pose)

    def predict(model, design):
        if design.name.startswith("probe/"):
            dx = first_offset if model == "AF3" else second_offset
        else:
            dx = .15 if model == "AF3" else -.10
        if (model == "ESMFold2" and design.name.endswith("/ProteinMPNN")
                and (scenario == "keep" or not design.name.startswith("probe/"))):
            dx -= .05
        moved = design.pose.antibody.move(np.eye(3), [dx, 0, 0])
        return Fold(replace(design.pose, antibody=moved), True, .86, .88)

    def relax(design):
        moved = design.pose.antibody.move(np.eye(3), np.array([0, 0, .08]))
        return Physics(replace(design.pose, antibody=moved), True)

    def similarity(design, loops):
        return [.4] * len(loops)

    seen = set()

    def run(parents):
        return design_round(parents, sample, predict, relax, similarity, seen)[0]

    print(f"模拟输入：以 {seed_name} 为起点。能结合，竞争不足。几何点表示结构，整数表示可变位置上的选择。")
    print("A 保留原摆位。B 先试一小批。模型预测和物理评分均为模拟值。")
    probe = replace(seed, name="probe", route="B", mutable=frozenset({1, 2, 3, 4, 5}))

    def propose(center):
        return local_placements(center, start.antigen.ca[4], (-20, 0, 20), (-2, 0, 2), (0,))

    pilot = run([probe])
    example = pilot[0]
    print(f"\n1. B 路线小试 · {len(pilot)} 个子代。以 {example.design.name} 为例")
    print(f"   对齐抗原后，与设计位置的偏差分别为 {example.af3_error:.2f} 和 "
          f"{example.full_error:.2f} Å，两次预测彼此相差 {example.between_models:.2f} Å。")
    decision, ranked = search_after_pilot(probe, pilot, propose, [], epitope=epitope,
                                          core=core, rules=rules, min_shift=.8, max_overlap=.9)
    print(f"2. 摆位决策 · {decision}")
    if pilot_feedback(pilot)[1]:
        print("   两次预测都复现原摆位，这批子代已通过模拟物理检查，可以直接参加父本筛选。")
        first = run([seed]) + pilot
    else:
        if not ranked:
            raise RuntimeError("示例的搜索范围内无合格摆位")
        (source, transform), placement, _ = ranked[0]
        print(f"   搜索起点 {source}；{len(ranked)} 条摆位提案通过几何和差异检查。")
        if transform == "预测摆位":
            print("   预测提示的摆位排第一，在这个摆位上重建识别环。")
        else:
            angle, x, y, z = transform
            print(f"   选中转 {angle}°、沿表面两轴移动 {x}/{y} Å、向外移动 {z} Å 的提案，再重建识别环。")
        backbones = list(build_backbones(seed, placement, [trial_builder], epitope=epitope,
                                         core=core, rules=rules))
        first = run([seed, *backbones])
    _, supported, _ = pilot_feedback(first)
    selected = choose_parents(supported, [])
    print(f"3. 选择下一轮父本 · {len(first)} 个首批复核结果中，{len(supported)} 个有双模型和物理支持。")
    print("   本例每条路线各取一个父本。同一路线的子代来自同一来源，按第二个预测的姿态偏差择优。")
    for r in selected:
        changed = sum(a != b for a, b in zip(r.parent.residues, r.design.residues))
        print(f"   路线 {r.parent.route} 选 {r.design.name}，偏差 {r.full_error:.2f} Å；相比父本改了 "
              f"{changed} 个位置。下一轮继承这些标记和该子代松弛后的坐标。")
    second = run([next_template(r) for r in selected])
    candidates = first + second
    # 合成的分项分数仅用于走通排序。
    parts = {r.design.name: (75 + i, 80, 72, 78, 70) for i, r in enumerate(candidates)}
    ordered = final_order(candidates, parts)
    print(f"4. 次轮推荐 · 下一批得到 {len(second)} 个复核结果。合并两批，按质量和多样性排序。")
    print("   名次  路线  子代  |  直接父本  |  骨架来源")
    for rank, r in enumerate(ordered, 1):
        print(f"   {rank:>2}    {r.parent.route}    {r.design.name}  |  {r.parent.name}  |  {r.parent.founder}")


def main(argv=None):
    import argparse

    parser = argparse.ArgumentParser(description="用合成数据演示首轮筛选和次轮迭代。")
    parser.add_argument(
        "--round", dest="stage", choices=("first", "second", "both"), default="both",
        help="first 只看首轮，second 只看次轮，both 串联两轮（默认）",
    )
    parser.add_argument(
        "--scenario", choices=(*SCENARIOS, "all"),
        help="次轮场景：shift 同向偏离（默认），split 方向分散，keep 保持原位，all 依次比较三种场景",
    )
    args = parser.parse_args(argv)
    if args.stage == "first" and args.scenario is not None:
        parser.error("--scenario 只适用于包含次轮的演示")
    seed_name = "seed" if args.stage == "second" else first_round_demo()
    if args.stage == "first":
        return
    scenario = args.scenario or "shift"
    for case in SCENARIOS if scenario == "all" else (scenario,):
        print(f"=== nanobot · 次轮 · {case} ===")
        demo(case, seed_name)


if __name__ == "__main__":
    main()

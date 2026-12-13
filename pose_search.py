# SPDX-License-Identifier: Apache-2.0
"""抗原坐标系中的刚体摆位、接触筛选与独立预测比对。坐标单位为 Å。"""

from dataclasses import dataclass, replace
from itertools import product
from math import cos, radians, sin

import numpy as np


@dataclass(frozen=True, eq=False)
class Chain:
    heavy: np.ndarray      # 重原子坐标，形状为 (n, 3)
    site: np.ndarray       # 每个重原子所属的残基，从 1 编号
    ca: np.ndarray         # 按同一残基映射排列的 Cα 坐标

    def __post_init__(self):
        for name in ("heavy", "ca"):
            xyz = np.asarray(getattr(self, name), dtype=float)
            if xyz.ndim != 2 or xyz.shape[1] != 3 or not len(xyz) or not np.isfinite(xyz).all():
                raise ValueError(f"{name} 必须是非空的三维坐标表")
            object.__setattr__(self, name, xyz)
        site = np.asarray(self.site)
        if (site.shape != (len(self.heavy),) or not np.issubdtype(site.dtype, np.integer)
                or site.min() < 1 or site.max() > len(self.ca)):
            raise ValueError("重原子须映射到有效的残基编号")
        object.__setattr__(self, "site", site)

    def move(self, rotation, shift):
        return Chain(self.heavy @ rotation + shift, self.site, self.ca @ rotation + shift)


@dataclass(frozen=True, eq=False)
class Pose:
    antigen: Chain
    antibody: Chain


def rmsd(a, b):
    if a.shape != b.shape or not len(a):
        raise ValueError("坐标必须按相同的残基映射配对")
    return float(np.sqrt(np.mean(np.sum((a - b) ** 2, axis=1))))


def align_antigen(reference, prediction):
    """按已配对的抗原 Cα 对齐整个复合物，保留抗体相对抗原的位移。"""
    a, b = reference.antigen.ca, prediction.antigen.ca
    if a.shape != b.shape or len(a) < 3:
        raise ValueError("抗原至少需要三个对应的 Cα")
    a0, b0 = a - a.mean(0), b - b.mean(0)
    if min(np.linalg.matrix_rank(a0), np.linalg.matrix_rank(b0)) < 2:
        raise ValueError("对齐点不能共线")
    u, _, vt = np.linalg.svd(b0.T @ a0)
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    rotation = u @ vt
    shift = a.mean(0) - b.mean(0) @ rotation
    return Pose(prediction.antigen.move(rotation, shift), prediction.antibody.move(rotation, shift))


def pose_error(reference, prediction):
    return rmsd(reference.antibody.ca, align_antigen(reference, prediction).antibody.ca)


def local_placements(start, pivot, angles, lateral, outward, *, tilt=False):
    """绕界面法线旋转或绕切向倾斜，再沿两个切向平移、沿法线外移。"""
    pivot = np.asarray(pivot, dtype=float)
    normal = start.antibody.heavy.mean(0) - start.antigen.heavy.mean(0)
    if np.linalg.norm(normal) < 1e-8:
        raise ValueError("无法从两个链的中心确定界面法线")
    normal /= np.linalg.norm(normal)
    axis_hint = np.eye(3)[np.argmin(np.abs(normal))]
    tangent = np.cross(normal, axis_hint)
    tangent /= np.linalg.norm(tangent)
    across = np.cross(normal, tangent)
    axis = tangent if tilt else normal
    x, y, z = axis
    cross = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    for angle, dx, dy, dz in product(angles, lateral, lateral, outward):
        theta = radians(angle)
        rotation = (np.eye(3) + sin(theta) * cross + (1 - cos(theta)) * (cross @ cross)).T
        shift = pivot - pivot @ rotation + dx * tangent + dy * across + dz * normal
        yield (angle, dx, dy, dz), replace(start, antibody=start.antibody.move(rotation, shift))


@dataclass(frozen=True)
class InterfaceRules:
    contact: float = 5.0
    clash: float = 1.8
    min_pairs: int = 10
    min_target: int = 6
    min_binder: int = 6
    min_epitope: int = 4
    min_core: int = 1


def contacts(pose, rules):
    """按重原子距离找接触，再按跨链残基对去重。"""
    a, b = pose.antigen, pose.antibody
    pairs, clashes = set(), 0
    for start in range(0, len(a.heavy), 64):
        delta = a.heavy[start:start + 64, None] - b.heavy[None, :]
        squared = np.einsum("ijk,ijk->ij", delta, delta)
        i, j = np.nonzero(squared < rules.contact ** 2)
        pairs.update(zip(a.site[start + i].tolist(), b.site[j].tolist()))
        clashes += int(np.count_nonzero(squared < rules.clash ** 2))
    return pairs, clashes


def interface_score(pairs, clashes, epitope, core, cdr, rules):
    """先检查硬门槛，再按核心位点覆盖和识别环接触比例给出排序键。"""
    target = {a for a, _ in pairs}
    binder = {b for _, b in pairs}
    core_hits, epitope_hits = len(target & core), len(target & epitope)
    if (clashes or not pairs or len(pairs) < rules.min_pairs or len(target) < rules.min_target
            or len(binder) < rules.min_binder or epitope_hits < rules.min_epitope
            or core_hits < rules.min_core):
        return None
    loop_pairs = sum(b in cdr for _, b in pairs)
    return core_hits, loop_pairs / len(pairs), epitope_hits, loop_pairs


def rank_placements(start, proposals, tried, *, epitope, core, cdr, fixed_sites,
                    rules, min_shift, max_overlap):
    """输入均在同一抗原坐标系。近似旧摆位按框架位移和接触图重合度过滤。"""
    fixed = np.asarray(sorted(fixed_sites), dtype=int)
    if not len(fixed) or fixed.min() < 1 or fixed.max() > len(start.antibody.ca):
        raise ValueError("需要有效的框架位置来比较摆位")
    original, _ = contacts(start, rules)
    references = [p.antibody.ca[fixed - 1] for p in (start, *tried)]
    ranked = []
    for label, pose in proposals:
        if min(rmsd(pose.antibody.ca[fixed - 1], old) for old in references) < min_shift:
            continue
        pairs, clashes = contacts(pose, rules)
        overlap = len(pairs & original) / max(1, len(pairs | original))
        score = interface_score(pairs, clashes, epitope, core, cdr, rules)
        if score is not None and overlap <= max_overlap:
            ranked.append((label, pose, score))
    return sorted(ranked, key=lambda item: item[2], reverse=True)

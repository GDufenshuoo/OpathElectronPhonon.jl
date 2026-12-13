# 双格点的能量与配对 {#guide-dimer-1}

取两个格点，上下自旋各一个电子，以跃迁参数 $t=1$ 为能量单位。这里 $U=1.2$，$\omega=1.8$，$g=0.75$，$\beta=1.2$。电子可以在格点之间跳跃，静态位移公式已不足以计算热迹。

<<< ../../../../../shared/elph/dimer.jl

## 两个时间网格 {#guide-dimer-2}

`run_elph_lrfep` 使用固定的 `P`。`solve_superconducting_lrfep` 对同一批随机数构造 $P$ 和 $2P$ 两组路径。若主要离散误差正比于 $\Delta\tau^2$，则 $(4U_{2P}-U_P)/3$ 可消去首项。自由能采用同样的外推。`use_richardson=false` 返回细网格结果。

配对与电荷关联取自细网格。`trotter_err_est` 是用两个网格差值构造的经验估计。要检查是否已进入二阶收敛区间，还应继续加倍网格。

## 关联函数 {#guide-dimer-3}

令 $\Delta_i=c_{i\downarrow}c_{i\uparrow}$。`S_pair` 对 $\langle\Delta_i^\dagger\Delta_j\rangle$ 的所有矩阵元求和再除以轨道数，`S_cdw` 对密度关联交替加减。这里归一化的 s 波形状因子给出与 `S_pair` 相同的值。参见[截断对角化对照](../../reference/validation/)。

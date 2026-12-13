# 迟滞场与固定粒子数 {#guide-fields-1}

每个声子模式由正频率 $\omega_a$ 和实对称矩阵 $G^a$ 描述。两个自旋分量使用相同的耦合矩阵。

$$
H=H_{\rm el}+\sum_a\left[\omega_a b_a^\dagger b_a+
(b_a+b_a^\dagger)\sum_{ij\sigma}G^a_{ij}c^\dagger_{i\sigma}c_{j\sigma}\right].
$$

时间步长为 $\Delta\tau=\beta/P$。把一个模式的独立标准正态向量 $\eta$ 左乘下三角因子得到 $\phi=L\eta$。协方差 $LL^\mathsf T$ 的每行之和等于 $2\Delta\tau/\omega$。若独立地抽取每个时间片的场，就会丢失跨片关联。

<<< ../../../../../shared/elph/retardation.jl

## 从传播子提取热迹 {#guide-fields-2}

给定单粒子传播矩阵 $B$，$\det(I+zB)$ 中 $z^n$ 的系数就是固定 $n$ 个同自旋电子的迹。两种自旋的系数相乘给出该路径的电子迹。`canonical_one_rdm` 同时求出单体密度矩阵，其迹为 $n$。

`centering=:hartree` 使用固定电子数的平均场估计平移，`:uniform` 使用均匀占据，`:none` 保留未平移的场。比较不同设置时，应同时核对能量、误差和有效样本数。含库仑场的电子迹可能出现负贡献。

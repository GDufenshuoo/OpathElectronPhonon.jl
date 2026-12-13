# 单格点极化子与双极化子 {#getting_started-1}

在单格点固定上下自旋电子数，记电子总数为 $N$。振子感受到的源是 $Ng$。对振子配方并扣除自由振子项后，

$$
E_N^{\rm eff}=\epsilon N+U\,\delta_{N,2}-\frac{(Ng)^2}{\omega},\qquad
2E_1^{\rm eff}-E_2^{\rm eff}-E_0^{\rm eff}=\frac{2g^2}{\omega}-U .
$$

取 $\epsilon=-0.3$、$U=0.8$、$\omega=1.4$ 和 $g=0.7$，结合能为 −0.1。按这个符号约定，只有正值才表示同一格点的两个电子更有利。

## 安装与运行 {#getting_started-2}

在 Julia 1.10 或更新版本下使用独立版 Opath.jl 0.1 和 FeynmanVernonBath.jl 1.1。在电声包目录执行以下命令。若两个依赖位于其他目录，可替换这两个路径。

```sh
julia --project=. scripts/setup.jl ../Opath.jl ../FeynmanVernonBath.jl
julia --project=. examples/atomic.jl
```

<<< ../../../../shared/elph/atomic.jl

## 核对总能量 {#getting_started-3}

取 $\hbar=k_B=1$，声子哈密顿量采用 $\omega b^\dagger b$，省略零点能。根包 FCI 给出电子能量，标量浴给出耦合位移，`free_phonon_thermo` 补回自由振子。$\beta=1.8$ 时，总内能分别为 −0.5275002705 和 −1.0775002705。

若用 `hubbard_holstein_model` 且 `g=0`，构造器省略声子模式。要保留自由声子热力学贡献，可显式传入零耦合矩阵的 `PhononMode`。

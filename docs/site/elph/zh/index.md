# 电子与声子 {#elph-1}

一个电子使局域振子的平衡位置移动。两个电子在同一格点时，位移加倍，能量降低量变为四倍。这个平方关系让声子诱导的吸引能够抵消一部分库仑排斥。

<PolaronFigure />

## 三个包怎样配合 {#elph-2}

Opath.jl 给出低秩电子相互作用和固定粒子数热迹。FeynmanVernonBath.jl 计算时间片积分后的周期协方差。OpathElectronPhonon.jl 将两者结合，采样电子传播子并求能量和关联函数。

先看[单格点的解析解](getting_started/)，再看[迟滞场](guide/fields/)如何进入传播。引入跃迁后，可以计算[双格点的配对关联](guide/dimer/)和[多带模型的不同配对通道](guide/multiband/)。

[数值验证](reference/validation/) · [API 参考](reference/api/)

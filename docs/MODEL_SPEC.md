# MODEL_SPEC v0.7 — 机制相图、物理时间尺度与合成可辨识性

当前规范：v0.7（机制精修、边界容许域与独立QMC重复）+ v0.4（守恒离散）+ v0.3（固定物理先验）。
Gate2R 已获人工授权；本轮封存后等待审核，Phase3继续冻结。以下 v0、v0.1、v0.2 段落保留为历史，发生冲突时以
v0.3 物理批复、v0.4 守恒离散及文末 v0.5 机制/诊断条款为准。

## 历史：Gate 0 v0

项目：fecd-corneal-deswelling。仅定义本构和健康稳态审计，不实施 FECD 拟合、反演或瞬态临床模拟。
本规范是选定的降阶模型，不能称为已复现 Vanone 的细胞电解质模型。

## 坐标、几何与质量守恒

取正方向由泪液向房水。单位参考面积固定（平面应变、忽略横向面积变化），干组织不可压缩；水/干组织质量比 w=m_water/m_dry（kg/kg）。单位面积干质量 M（kg/m²）均匀分配到干质量坐标 ξ∈[0,1]，dm_dry=M dξ。

\[
x(\xi,t)=\int_0^\xi\mathcal J(w)\,d\eta,\quad
\mathcal J=M(1/\rho_s+w/\rho_w),\quad H_s=\int_0^1\mathcal J\,d\xi.
\]

这里 J 是有量纲的 dx/dξ（m），不是无量纲形变 Jacobian。干参考厚度 Hd=M/ρs；θ=ρs w/ρw，J=Hd(1+θ)。H_total=H_s+H_nonstromal，临床 500–580 μm 的闸值比较总角膜厚度，不能把基质厚度直接当 CCT。上皮暂用固定附加厚度，无法预测上皮自身水肿。

q 为相对干骨架的体积水通量（m/s）。参考微元水量 M w/ρw，故
\[
{M\over\rho_w}\partial_t w=-\partial_\xi q,\quad
q=-{k(w,\xi)\over\mu\mathcal J}\partial_\xi\Psi,\quad
{M\over\rho_w}\partial_t w=
\partial_\xi\left[{k\over\mu\mathcal J}\partial_\xi\Psi\right].
\]

Ψ=p_load−Π(w,ξ)−π_lac 是水势压力（Pa），p_load 为规定的厚度向约束压力；这是有效应力平衡后的闭合，不另解三维应力。基线 π_lac=0。Pi 随 w 下降，因此 Ψ_w>0，PDE 正向扩散。积分得 dH_s/dt=q(0)−q(1)，应作为后续守恒检验。干坐标固定材料身份并自动追踪移动表面；固定欧拉网格须另处理骨架对流、边界移动和干质量守恒。

## 非均质本构

s(ξ)=(1+tanh((ξ−1/3)/δ))/2；δ=0 时采用阶跃，界面要求 q 与 Ψ 连续，w 可以跳变。注意干质量前 1/3 并不严格等于湿厚度前 1/3，文献深度须先转换。

A(ξ)=(1−s)Aa+s Ap，k0(ξ)=(1−s)ka+s kp。
Π=A(ξ)(w/wr)^(-n)，k=k0(ξ)(w/wr)^m，n>0、k0>0、w>0。

这是可审计的幂律候选族；尚未核实的经验系数不归于任何作者。可替代指数族 Π=A exp[−b(w−wr)] 在本轮未启用。切线约束模量 K=∂Ψ/∂θ=(ρw/ρs)nΠ/w；此模量不是拉伸 Young 模量。前后刚度、膨胀压和渗透率比值缺少核实范围，不把结构观察直接转换为数值先验。

## 膜边界及符号

对左至右膜：q=Lp[ΔP−σΔπ]+Jpump。Lp 单位 m/(Pa s)，σ∈[0,1]，Jpump 单位 m/s；正泵指向房水。

基质水势 Ψ 已含基质固定电荷膨胀作用。采用相对于共同等渗基线的额外可渗/不可渗小溶质压力 π，以免将基质 Π 再作为膜渗透压重复计数：

q(0)=Le[(pT−Ψ0)−σe(πT−πs0)]；
q(1)=Ln[(Ψ1−pA)−σn(πs1−πA)]+Jpump。

本轮健康求解器限定额外 πs=0，Π 经 Ψ 进入。需要多溶质时以 Σσ_iΔπ_i 替代单项，并增加溶质守恒。Jpump 是有效主动水通量，不能直接用 ATPase 离子通量替代；Vanone 2025 的细胞膜/紧密连接参数也不能直接当整层 Lp。若用其机制模型计算主动通量，则不能同时额外叠加同一主动贡献。

## 工况解耦

A：闭眼时 tear 蒸发项 E=0；开眼后 E 恢复。可用固定泪液体积 V 的盐浓度守恒 dC/dt=(E/V)C−(Q/V)(C−C_in) 加药项，πT=RT(C−C_ref)。此处 E 与 Q 单位须同为 m³/s，V 为 m³；闭眼平衡和开眼平衡分别规定。Gate 0 不指定未核实 E、Q、V、T。

B：接触镜缺氧引起乳酸有效渗透负荷 π_lac(ξ,t)≥0，例如 ∂tπ_lac=S_hyp(ξ,t)−π_lac/τ_lac，必要时增加空间扩散及膜溶质通量。脱镜后 S_hyp 关闭，负荷逐渐清除；不能只把泪边界改为纯水。该有效项为降阶占位机制，尚无可运行乳酸参数。不得把 PRPH 恢复实验视作闭眼蒸发实验。

## 高渗泪膜与尺度

额外高渗压力 u：du/dt=−λclear u+Σ Δπj δ(t−tj)，πT=πT,base+u；跨脉冲 u(tj+)=u(tj−)+Δπj，脉冲间指数衰减。眼膏持续释放可增加 depot ODE；单指数清除不能预设等同于眼膏机制。这里不把盐浓度名义百分比直接当接触角膜的压力。

在均质参考态，Cθ=1/K [Pa^-1]，B=k/μ [m²/(Pa s)]，H=Hs：

τstroma=H² Cθ/B；τendo=H Cθ/Ln；τepi=H Cθ/Le；τtear=1/λclear。

D1=τstroma/τendo=H Ln/B（大值意味着基质相对更慢）；D2=τtear/τepi（小值意味着高渗在显著上皮输水前已消退）。这两个数不是唯一的相图约定，定义在此冻结。非均质时稳态审计仅给后部参考值近似；真正恢复时间由线性算子的特征值决定，并受双膜串并联阻力影响，不能等同于 PRPH 的倒数。

量纲：M/ρw 为 m；质量方程两侧 m/s；k/μ/J 为 m/(Pa s)；势梯度 Pa 因 ξ 无量纲，得到 m/s；H² Cθ/B、H Cθ/Lp、1/λ 均为 s；D1、D2 无量纲。

## 模型族自由度冻结（未来允许推断，Gate 0 全部不拟合）

所有模型共享先验 M、ρ、μ、wr、A、n、k0、m、膜 Lp/σ、压力与健康泵通量。几何/边界/乳酸工况参数须独立测定；不将这些缺失项隐含算作可调参。

|模型|自由参数（精确列表）|数目|规定|
|---|---|---:|---|
|M0|ΔH0, τ|2|H∞由独立晚期测量固定；H=H∞+ΔH0 exp(−t/τ)|
|M1|gP|1|均质基质；Jpump=gP Jhealthy；Ln固定|
|M2|gP|1|固定 Aa/Ap、ka/kp、δ 的非均质先验；不额外拟合深度比|
|M3|gP, gA, gk|3|M2 中 Aa/Ap 同乘 gA，ka/kp 同乘 gk|
|M4|gP, gA, gk, Δπpulse, λclear|5|M3 加动态泪膜；给药次数/时刻固定，多次给药共用单次幅度|

gP∈[0,1]，gA,gk>0；不预设可识别性。非均质数值 BVP 使用 δ=0.02（数值建模选择，不是文献先验）；临床推断前须验证阶跃极限及网格敏感性。FECD 初始水合分布必须来自对应工况的预处理，不在本轮生成。不能同时自由改变泵与渗漏并仍声称只用一个内皮自由度。

## 求解和拒绝策略

健康稳态 ∂ξq=0，解 Ψ,q 的 BVP，再由 w=wr[A/(p_load−Ψ)]^(1/n) 反演本构，不是统计参数反演。只接受正 Π 域。缺少任一关键先验即 BLOCKED_MISSING_PRIORS；求解器失败或厚度/闭合失败保留诊断，不调参。通量容差 1e−10 m/s 是本轮数值阈值，非生理常数。BVP tol=1e−7，最多3000节点，只用于未来先验齐全后的健康检验。本轮不以测试用合成数据替换文献先验。

# v0.1 Gate 0R 修订（2026-12-17，覆盖上文冲突条款）

1. 固定非基质厚度近似已获人工批准，依据为用户所提供 Cieplucha 汇总中夜间增厚 >90% 位于基质。此批准不提供非基质厚度的具体数值；数值仍须原文来源。
2. 双本构原生支持：power_law 为 Π=A(w/wr)^−n，反演 w=wr(A/Π)^(1/n)，K=(ρw/ρs)nΠ/w；exponential 为 Π=A exp(−bw)，反演 w=log(A/Π)/b，K=(ρw/ρs)bΠ。指数族要求 0<Π<A；Π=A 对应干极限 w=0，不在本轮正水合域。A、n/b 可按深度定义；目前代码共同指数，深度仅改变A。参数表 swelling_law.family 必须来自原文，不允许对指数表二次拟合幂律。当前原生族尚未核实，生产 family=null，不能默认为已选幂律。
3. 整层有效 Le,Ln,σe,σn,Jpump 口径批准。Vanone 官方XML Results/Discussion 与 table 4 给 Qbar=2.4e−9 m/s，文献比较约1e−8 m/s。区间仅作量级锚点，不是人群统计区间。其隔离内皮在规定浴液下的净流不是健康整角膜边界的完整参数集，不把细胞 Lp 直接当 Ln。只用一次有效 Jpump；不再叠加该模型的离子泵等效水项。
4. 压力基准核对待原文：一般厚度向总应力 σnn=−P_ext，固定电荷的膨胀压力通过有效应力关系得到吸液压力 p_imb=P_ext−Π（压缩取正）。换成共同大气表压后，常数大气压项消去；后表面房水边界仍可为 IOP。常数 p_load=0 与 p_load(ξ)=IOP ξ 是两个不同的力学闭合，后者引入 ∂ξ p_load 并改变 Darcy 驱动，不能仅通过改压力零点互换。曲面壳的面内张力平衡 IOP，不能未经推导把整个 IOP 施加为均匀厚度压缩。Leung/Klyce 原文尚未完成核查，以上为候选闭合的数学辨析，不作为两文献已确认的结论。**最终压力选择 PENDING_PRESSURE_CONVENTION，H0必须阻断**，不继承v0的常数载荷作为已验证选择。
5. λclear 缺失不阻断健康稳态或前三个时间尺度；仅令 τtear 和 D2 为 null。网格细化入口 nodes 已开放；目前只有合成解析态的网格检查可执行，真实健康态网格检查仍待先验与压力定义齐全。

# v0.2 Gate 0R2 原文冻结（覆盖 v0/v0.1 压力待定条款）

原文来源：Leung 2011 本地PDF，MinerU全文；Appendix A1–A8（PDF p16/印刷p486），正文Eq4/7/9，Tables1–4（PDF p4/印刷p474）。Klyce 1979 Eq2e/2f（PDF p6–7）作独立核对。

## 原生本构、压力及方向

Leung：Π(w)=γ exp(−w)，γ=2.41×10^6 Pa（Table4，已目视核对）；B(w)=k/μ=8.63×10^−14 w^4 m²/(Pa s)（Table3）。密度ρd=1490 kg/m³，干体积厚78 μm。项目归一化干坐标的J=Hd[1+ρd w/ρw]与原文A3完全等价，M=ρd Hd。w_ref=3.45仅为原文反应率坐标换算参考，不是原文已求得的开眼水合度。

原文x正向从房水到泪液，与本项目ξ相反。全局反向后所有通量变号，Π和压力不变。原文A7的流体静水压力是

P=IOP−Π，IOP=2670 Pa（相对大气压），pA=2670 Pa，pT=0 Pa。

因此本项目健康参考选择常数p_load=IOP，Ψ=P；不把p_load取0，也不按IOP ξ构造线性应力。吸液压力是流体相对外部浴液的压力偏差：后侧P−pA=−Π；相对泪液P−pT=IOP−Π。这两个偏差使用不同外部基准，不能混称为同一个跨膜Δp。Klyce Eq2f给P_j=P_aqueous−S_j，与此结构一致；其理由是IOP引起的张力主要由前部胶原层承受，并不是厚度方向线性总应力假设。

**跨来源幅度冲突**：Klyce参数化页（PDF p9/印刷p115）γ=2.41×10^6 dyn/cm²，转换为2.41×10^5 Pa；Leung Table4字面为2.41×10^6 Pa，相差10倍。两文均保留原值，禁止默默更正Leung。需作者勘误/独立依据判定，不能凭得到厚度好看来选择。

开眼泪液的指定参考采用正文4.10和Appendix A11明确给出的308 mOsM，房水300 mOsM；Table1 open/closed标头下的300/308顺序与正文相反，不能机械照抄。正文4.11又把300 mOsM作为一项no-lens开眼算例的起点；不同情景必须分开登记，308并非所有图共同边界。RT乘总浓度只给总渗透压；原文Eq4需要各物种浓度差及反射系数，不能仅由这两个总值构成正确膜边界。

## 整层降阶的适用边界（H0前置审查）

Leung的水膜流为 Lp[Δp−Σσ_i(RT Δc_i+z_i cbar_i F Δφ)]，并没有可独立赋值的主动水通量。原文Na/Cl/L等与B的σ不同，σ_endo不能取Na系数代替全部离子。主动HCO3项单位为mol/(m² s)，通过浓度与电势解影响水流；严禁直接转换为m/s或与相同机制的渗透泵水重复相加。有限厚度上皮还有独立Darcy阻力；固定其厚度不等于忽略其阻力。原文A5含代谢产水、A6含溶质密度贡献，因此膜净水量也并非严格相同。

现有两状态(P,q)标量BVP既不求多离子浓度与电势，也未含上皮体积阻力及产水。它能验证独立给定的有效膜模型，**不能直接称为Leung原生单源模型**。本轮必须在生产入口返回BLOCKED_SOURCE_MODEL_INCOMPATIBILITY，而不是随意填sigma或用原文图21的约12 μL/(cm²h)输出当作新增独立泵输入。multispecies_water_flux实现原生膜水流分项，但尚不是完整多物种BVP。

后续解封有两种可审查路线：实现并验证原生稳态多物种/电势系统（仍属于稳态前置工作），或获得独立确定的有效膜降阶数据。未经人工确定不能把二者混成单源裸跑。

## 物种闸值

Leung全文明确称human cornea模型，部分系数继承兔角膜研究；报告必须保留这种来源层级。Klyce的实验是rabbit，若以后使用其单源参数则应用对应原文参考厚度，不能用人眼500–580μm判失败。BVP已支持显式reference_cornea.total_thickness_range_m；此区间只作事后验收，不进入求解或调参。

# v0.3 Gate 0R3 人工批准的有效水模型（现行规范）

本节覆盖v0.2关于生产入口必须复现多离子模型的要求。模型是人工批准的水力–渗透有效闭合，并非Leung原生多离子、上皮体积阻力和代谢产水模型的逐项复现。仅用于健康稳态前置审核；不运行瞬态、反演或FECD拟合。

## 单位与参数冻结

Darcy q=−B ∂xP，故[B]=L²/(Pa·s)=L⁴/(force·s)。1 cm⁴/(dyn·s)=10^−8/10^−5=10^−3 m²/(Pa·s)，B=8.63e−18 w⁴ m²/(Pa·s)。此前cm²/(dyn·s)到10 m²/(Pa·s)的转换错误，已弃用，旧转换键必须拒绝。Leung基质传导率在Table3而非Table4；已有Markdown与原页面单位标签为cm²，不能声称原页明确印有cm⁴，也不能仅凭OCR判断印刷勘误。此处按Darcy量纲和人工批复纠正单位解释，保留原标签；不是已取得的出版商正式勘误。

Π=γ exp(−w)，活跃γ=2.41e5 Pa，来自Klyce的2.41e6 dyn/cm²；在w=3.45时Π≈7650.7 Pa≈57.385 mmHg。LeungTable4原始2.41e6 Pa以RECORDED_UNIT_DISCREPANCY_10X单独保留，不用于活跃计算。其余ρd、干厚度、固定非基质厚度与膜Lp维持先前文献值；这是明确批准的跨来源有效参数组合，不称为未修改的Leung单源复现。

## 健康开眼/闭眼有效边界

正q仍由泪液向房水。p_load=pA=2670 Pa，pT=0，Ψ=p_load−Π，q=−B/J ∂ξΨ，稳态∂ξq=0，H_s=∫Jdξ。

内皮：q(1)=Ln(Ψ1−pA)+Jpump=−LnΠ(w1)+Jpump。

Jpump=12 μL/(cm²h)=12×10^−9/10^−4/3600=3.333333333333e−8 m/s。原文汇总泵出在本降阶模型中只使用一次，省去独立内皮渗透/电势项；其零分项是模型定义，不表示真实内皮σ=0。Vanone2.4e−9 m/s保留为隔离内皮净通量对照，不参与边界输入。

上皮：q(0)=Le[(pT−Ψ0)−σeffΔπT]，ΔπT=RT(CT−CA)。反射系数实际来自Leung Table2而非Table4；Na⁺与Cl⁻都为0.79，分别计算作对照，绝不作16物种平均。CT的mOsM即mOsm/L，数值等于osmole/m³，8 mOsM对应8 mol osmole/m³。

H0-Open：CT=308，CA=300，ΔC=8；H0-Closed：CT=CA=300，ΔC=0。二者是独立静态边界情景，其厚度差不代表已模拟闭眼至开眼动态路径。上皮/内皮厚度固定相加51.5μm；上皮体积阻力在本批准闭合中不另求。

## 数值方法、尺度与闸值

解状态u=Ψ/10⁴Pa、v=q/10^−8m/s，方程u'=−J(10^−8)v/(B10⁴)、v'=0，边界残差也按10^−8m/s缩放。缩放是数值条件化，不修改任何物理参数。solve_bvp tol=1e−9，bc_tol=1e−10（无量纲），max_nodes=10000。输出实际边界与净通量残差按m/s检查，不用求解器状态替代物理闭合。负水合/Π非正域迭代会失败并保留诊断。

三档51/101/201为各自独立初始网格；求解器可自适应增节点，必须记录最终节点数。解在对应N点输出网格用Simpson积分计算厚度。这是自适应配点BVP对初始/输出网格的收敛检验，不称为严格固定网格有限差分阶数实验。

真实稳态上的空间平均储水系数Ceff=H_s^−1∫C(w)Jdξ，C(w)=ρd/[ρw bΠ(w)]；Beff=H_s/[∫J/B(w)dξ]为物理坐标谐均传导率。定义τs=H_s²Ceff/Beff，τn=H_sCeff/Ln，τe=H_sCeff/Le，D1=τs/τn=H_sLn/Beff。它们是解上代数特征尺度，不是瞬态特征值或拟合恢复时间。

验收：总厚度500–580μm；膜净通量守恒与边界残差<1e−10m/s；相邻网格H_s、端点w相对差<1e−4，|q|>1e−12m/s时相对差<1e−3，否则绝对差<1e−13m/s。按原参数裸跑，不得为通过厚度闸值调参。H1仍PENDING_HETERO_PRIOR，不阻断本次H0数值门槛。

## v0.4 — Phase 1 conservative transient discretization (2026-12-17)

This section supersedes prior numerical-method proposals. All v0.3 physical values,
membrane closure and pressure conventions remain frozen. Only the expressly authorized
forward pump multiplier gP changes between diagnostic experiments; it never modifies
parameters_prior.json. H1 is deferred.

Let dx=1/N, xi_i=(i+1/2)dx, J=M(1/rho_s+w/rho_w), and a=M/rho_w [m].
The unknown w_i is the cell **average** of hydration, not a moving physical mesh value.
Hs=(1/N)sum J_i, Htotal=Hs+Hnonstromal. Finite volumes satisfy

    a dw_i/dt = -(q_(i+1/2)-q_(i-1/2))/dx.
    Psi_i=p_load-Pi(w_i)-pi_lac(xi_i,t), D_i=B(w_i)/J_i.
    D_face=2 D_i D_(i+1)/(D_i+D_(i+1)).
    q_face=-D_face*(Psi_(i+1)-Psi_i)/dx.

D has units m/(Pa s); q has units m/s. Opposite contributions of every internal
face cancel exactly. Summation gives dHs/dt=q_left-q_right. The optional prescribed
pi_lac field has Pa units, contributes to potential only, and creates no water source.
Its physiology is uncalibrated; Gate 1 uses synthetic loads only.

For boundary half cells, let h=dx/2. Use the adjacent center D and eliminate the
surface potential algebraically between Darcy and the frozen membrane equations:

    q_left = Le*(pT-Psi_0-sigma*delta_pi)/(1+Le*h/D_0)
    Psi_left=Psi_0+q_left*h/D_0
    q_right = [Ln*(Psi_last-pA)+Jpump]/(1+Ln*h/D_last)
    Psi_right=Psi_last-q_right*h/D_last.

These are physical resistances in series, with no boundary hydration clamping.
Surface hydration is the analytic constitutive inverse of p_load-Psi_surface-pi_lac.
For a smooth profile, approximating the half-cell resistance by h/D_center has
O(dx^2) absolute error, hence O(dx^2) boundary-flux error at finite membrane
resistance. Interior harmonic fluxes and cell-average quadrature are second order
for smooth H0. Accuracy across future coefficient jumps requires a separate H1
verification; no smooth-order claim is made there. Gate 1 declares an expected
self-convergence order 1.8–2.2 for smooth H0 thickness, 4 h thinning and surface w.
Use differences between N=40,80,160: p_obs=log2(|f40-f80|/|f80-f160|);
this is self convergence, not error against an exact transient solution.

Time integration is solve_ivp BDF with an N+1 sparse Jacobian pattern: tridiagonal
hydration block, plus two nonzeros in the cumulative-influx row (first/last cells).
The last state z obeys z'=q_left-q_right [m/s], z(0)=0. Its atol is 1e-16 m;
hydration rtol/atol are declared per experiment. The affine invariant
Hs-Hs_initial-z is monitored without reconstructing z from Hs. Additionally,
4- and 8-point Gauss integration of independently evaluated fluxes over every
accepted dense-output step checks accumulation error; both methods and their
maximum disagreement are reported. This prevents a thickness-derived integral
from making the conservation check tautological.

Every switch and pulse timestamp explicitly terminates an integration segment.
Hydration and z are continuous. At a switch boundary fluxes are right-continuous.
For tear excess u [Pa], u'= -lambda_clear*u is evaluated analytically inside each
segment and u(t_j+)=u(t_j-)+amplitude_j is applied exactly before the next solve.
Both one-sided values are recorded, including terminal pulses. delta_pi=RT(CT-CA)+u;
1 mOsm/L = 1 osmol/m^3. No physiological clearance prior is introduced. The five-pulse
verification and lactate-interface experiment are SYNTHETIC_VERIFICATION_ONLY.

Any nonfinite/nonpositive w or Pi, invalid inverse surface hydration, or solver
failure returns FAILED_DOMAIN/FAILED_SOLVER with diagnostic context. No clipping
or parameter adjustment is allowed. Failed and unresolved finite-time periodic
runs are distinguished from demonstrated divergence.

Verification thresholds: two 120 h steady returns require <1e-4 relative errors
in Hs, both surface w and boundary q; mass error <1e-10 m; time-tolerance changes
in Hs and 4 h thinning <1e-5 relative. Periodicity requires successive full daily
H trajectories (same phase samples) to differ by <0.01 um, not only a stroboscopic
endpoint. Bounded convergence within ten cycles is reported separately from a
finite but not yet periodic run. Phase 1 includes no clinical fit or digitization.
The M0 fit is a three-parameter offset exponential fitted solely to the generated
healthy wake-up 0–4 h trajectory, with its source explicitly labelled SIMULATION.

Gate 1 numerical pilot: unrestricted adaptive maximum steps at rtol=1e-5 produced
1.7334317987e-5 relative change in 4 h thinning versus rtol=1e-7, exceeding the
predeclared 1e-5 threshold. The production solver uniformly limits max_step=600 s
(all experiments, all tolerances), and repeats the complete verification. This is
a time-resolution choice; no physical parameter or acceptance threshold changes.
The rejected pilot is retained in reports/phase1/initial_time_tolerance_diagnostic.json.

## v0.5 — Phase 2 storage correction, mechanisms and synthetic identifiability

Status: Phase 2 authorized; physical prior registry remains byte-for-byte frozen.
This section supersedes v0.4 time-scale interpretation only, not its PDE or fluxes.

### Physical strain storage and eigenmodes

With theta=rho_s*w/rho_w and J=(M/rho_s)(1+theta), a small physical strain obeys
 d(epsilon)=dJ/J=dtheta/(1+theta). For K=dPsi/dtheta, C_theta=1/K,
 C_epsilon=d(epsilon)/dPsi=C_theta/(1+theta).
Use current-volume weights: C_epsilon,eff=int(C_epsilon J dxi)/Hs,
 B_eff=Hs/int(J/B dxi). The official scales are Hs^2 C_epsilon,eff/B_eff,
 Hs C_epsilon,eff/Ln and Hs C_epsilon,eff/Le. Historical C_theta scales remain
explicitly labelled legacy_Ctheta_scales. D1=Hs Ln/B_eff is unchanged exactly;
D2=1/(lambda_clear*tau_epi_phys). A global division by 1+mean(theta) is not a
substitute for pointwise correction followed by averaging.

Linearize the **actual FVM hydration RHS**, excluding the passive cumulative-water
bookkeeping state (otherwise a spurious zero eigenvalue appears). Central differences
use relative steps 2e-5 and 1e-5 for an independent step check. Order eigenvalues by
largest real part first; tau_eig=-1/Re(lambda). Nominal N=80 linearization is at
a nonlinear FVM open equilibrium with a retained RHS residual. All N eigenvalues,
not only three, are tested for negative real parts. M3 also reports open-equilibrium
modes and distinctly labelled frozen morning modes. These are instantaneous modes,
not Floquet multipliers of a daily cycle. Heuristic scales need not equal the
slowest eigenmode; both membranes and profile-dependent coefficients act together.

### Mechanism family and pressure threshold

M1: homogeneous fixed stroma, one multiplier gP on Jpump.
M2: M1 + prescribed depth contrasts rho_A and rho_k; gk=gA=1.
M3: M2 + global mobility multiplier gk and swelling-amplitude multiplier gA.
M4: M3 + event-exact tear excess u and scheduled impulses/clearance.
The PDE, dry mass, nonstromal thickness and membrane coefficients remain unchanged.
These multipliers are scenario inputs, not replacements for literature prior values.

Let s=(1+tanh((xi-1/3)/delta))/2 and f_r=r(1-s)+s.
Set A(xi)=gamma*gA*f_rhoA/int(f_rhoA dxi), so the exact dry-coordinate arithmetic
mean is gamma*gA, also for finite delta. Set
 B(w,xi)=B0(w)*gk*f_rhok*int(1/f_rhok dxi).
At any fixed reference hydration the harmonic mean of B/B0 is gk. At delta->0,
Aant/Apost=rho_A with Aant/3+2Apost/3=gamma*gA. The mobility contrast preserves
its harmonic reference, not its arithmetic reference. Exact continuous integrals
are evaluated by quadrature, not renormalized separately on each N grid.
No shear modulus is converted into A or B. rho_A={1,2,4}, rho_k={1,.5,.25}
are MECHANISM_SENSITIVITY_ASSUMPTIONS, not extracted literature material ratios.

Retain the delta={.04,.02,.01,.005}, N={80,160} audit at gP=.6,rho_A=2,rho_k=.5.
Recommended delta=.01,N=160 follows the recorded pilot: relative to delta=.005,
|delta Hmax|<0.2um, |delta thinning4|<0.1um, |delta delta_w|<1e-4; N80->160
at the recommended width changes Hmax by <0.02um. A narrower transition changes
the mechanism hypothesis as well as its numerical resolution; no exact sharp-layer
solution is asserted. Posterior edema fraction integrates the posterior 2/3 **dry**
coordinate, with exact fractional-cell weights at xi=1/3, divided by total night gain.

Pressure decompensation means reconstructed anterior surface Psi>pT=0, equivalently
Pi_surface<p_load=pA for no lactate. It is distinct from unbounded swelling or solver
failure. Morning threshold uses the converged 16h-open/8h-closed orbit. Persistent
**all-open** threshold uses the infinite-time constant-open equilibrium; a second,
separate cyclic-bedtime threshold is also reported. Scan gP=.05..1, bracket roots
by Brent with gP xtol=1e-6; check gP=0 as an explicitly labelled physical endpoint.
Absence of a bracket is a result, not permission to change osmolarity or return a
fabricated root. For open drive 8mOsm, tears can sustain passive drainage without
an active pump; persistent pressure decompensation need not occur at any gP>=0.

M3 grid: gP={.2,.4,.6,.8,1}, gk=geomspace(.05,2,6), gA={.6,1,1.5}, with fixed
rho_A=2,rho_k=.5,delta=.01,N160. Daily same-phase H differences <.01um are required,
up to 40 cycles; finite unconverged cases are labelled, never treated as periodic.
Report PRPH_equiv=100*[1-(1-thinning4/overnight8h)^(1/4)] only when fraction lies
in [0,1). This is a simulated overnight-amplitude normalization and is not the
hypoxic contact-lens PRPH experiment. M0 fits use model trajectories only.

Nominal internal labels: D1<.5 endothelium, .5<=D1<=2 mixed, D1>2 stroma.
Compare with frozen-reference eigenvalue sensitivities from +/-1% Ln and B:
share_B=|dln(tau_eig)/dlnB|/(|dln(tau_eig)/dlnB|+|dln(tau_eig)/dlnLn|).
Share<1/3, 1/3..2/3, >2/3 define the three sensitivity classes. The reference profile
is held fixed in these derivative experiments to isolate operator resistances;
this is not a re-equilibrated parameter derivative. Report disagreement rates,
not an assumed match. Repeat open DeltaC={2,4,6,8}mOsm at the representative M3 point.

### Tear protocols, input derivation and response-map conventions

The registered clinical summaries contain no verified minute-by-minute protocol.
S1 assumes impulses at 0,30min; S2 assumes 0,12,24,36,48min; these are conceptual
schedules, not reproductions of trial methods. S3 has one impulse and 7.5 times
the base half-life (a mechanism assumption, not an inferred ointment clearance).
S0 is the same initial orbit with untreated open boundary. Base half-life grid
={1,2,5,10,20,40,60}min; actual S3 half-life={7.5..450}min. Logarithmic scanning
uses lambda=ln2/half-life, so tau_tear=half-life/ln2. No physiological lambda is
written into parameters_prior.json.

Assuming 5% means 5g/100mL (w/v), stock NaCl is 50g/L. NIST Chemistry WebBook
reports molar mass 58.443g/mol (https://webbook.nist.gov/cgi/cbook.cgi?ID=C7647145).
The **ideal** fully dissociated model gives C_stock=2*(50/58.443)*1000 osmol/m^3.
At 308.15K the excess over a 308mOsm tear baseline is RT*(C_stock-308), not RT*C_stock.
Mixing fraction f=Vretained_drop/(Vtear+Vretained_drop) gives delta_pi=f*stock_excess;
Vretained_drop/Vtear=f/(1-f). Derive f for .2,.7,1.5MPa, without assuming a measured
tear or retained-drop volume. Nonideal activity, epithelial salt transport and
mixing/evaporation are absent. Repeated additive impulses may exceed stock excess;
report this as outside the linear dilution interpretation, not as a clinical dose.

Extra60=Hcontrol(60min)-Htreated(60min). Rebound is the loss of this *extra gain*
between 60 and 240min, alongside gain at 120/240min and any overshoot above control.
This differs from absolute rethickening during natural recovery. S2 delivers 2.5x
the total impulse of S1 at equal per-drop amplitude; include a representative
matched-integrated-exposure check. Dose and frequency effects cannot be separated
by the unadjusted S1/S2 contrast alone.

Four response classes cross D1<=2 vs >2 with extra60<5um vs >=5um. The 3,5,10um
thresholds are **prespecified detection scenarios**, not independently validated
clinical thresholds. Plot (D1,D2) in separate dose/schedule facets: two dimensionless
numbers alone do not encode amplitude or pulse count. Report grid-interpolated
D2* crossings, left/right censoring and constitutive-domain failures. Do not
invent a boundary where the requested half-life range never crosses a threshold.
No claim that S1 must be ineffective or S2/S3 must be effective is built into code.

### Expected synthetic observations and identifiability

Unknowns are only theta=(gP,gk,gA); every other quantity including known heterogeneity,
dry mass, pressure baselines, timing, clearance and dose is fixed. Choose one actual
grid point per occupied D1 class and report any class not occupied. Design A contains
6 absolute CCT observations at t=linspace(0,4h,6), SD=2um each. Design B adds 6
posterior-minus-2*anterior layer-thickness asymmetries, SD=2sqrt(5)um, corresponding
to independent 2um layer measurements. CCT and the hypothetical layer instrument
are assumed independent. Design C adds the standardized S2 extra60 response at
.2MPa, 1min half-life, SD=2sqrt(2)um. These are synthetic noise/covariance assumptions,
not verified OCT specifications. Conditional results do not establish structural
identifiability when other parameters or observation offsets are unknown.

Use Asimov/noiseless expected data generated by the same PDE; Gaussian noise is
represented by the stated likelihood covariance. Central log-parameter derivatives
at +/-0.5% give FIM_log=S^T Sigma^-1 S. Also report FIM_theta, CRLB covariance and
SD in theta, rank, eigenvalues, log-space condition and correlation. Test step
halving at one truth. PSD improvement from extra observations is meaningful even
if a condition number increases. No rank deficiency or ridge is presumed.

At a mixed representative truth, profile gP and gk on explicit finite grids by
reoptimizing the other two log parameters with full PDE predictions. Bounds:
gP [.05,1], gk [.03,3], gA [.4,1.8]. Use difference step .002 in least_squares,
record convergence flags/optimality/bound hits, and preserve unresolved profiles.
Asimov global minimum is exactly zero; LR95 threshold is chi2_1(.95)=3.841459.
Grid-supported confidence sets are censored when cutoff is not crossed. A flat
finite profile is not proof of an unbounded structural degeneracy.

Sobol inputs are independent: gP uniform(.2,1), gk loguniform(.05,2), gA uniform(.6,1.5).
Use scrambled six-dimensional scipy.stats.qmc.Sobol (A,B), seed20261217, N=64 pairs
and 3 column-swapped AB matrices: 320 PDE evaluations. Report Saltelli first-order
and Jansen total-order estimators, N32-vs-N64 changes and 256 paired bootstrap
intervals. Bootstrap is a finite-design diagnostic, not a rigorous RQMC confidence
interval. Retain negative/above-one finite-sample estimates. This is a preliminary
global-sensitivity audit, with sampling uncertainty stated; no outcome-based
filtering of failed runs is permitted.

Gate 2 recorded exploratory amendment: the completed primary half-life range had
minimum valid extra60=6.41038um, so it could not populate a <5um response class.
Keep those primary results unchanged and add base half-life {.03,.1,.3}min as an
explicitly nonphysiological seconds-scale exploration. Final map rows identify
primary vs exploratory scope; the original map remains in
reports/phase2/regime_map_primary_requested_range.json. Threshold interpolation
uses adjacent **valid** states only and retains brackets. This extension locates
model response boundaries; it does not explain the EDEMAS trial or verify a
seconds-scale tear-clearance rate. A low-response region obtained only through
this extension is reported as outside the requested physiological-range hypothesis.

Profile optimizer implementation amendment: use absolute +/-0.002 steps in log
parameters, with one-sided differences only at the declared finite parameter bounds.
A relative diff_step vanishes at log(gA)=0 and is unsuitable for PDE finite-difference
noise. The initial interrupted optimizer log is retained; final profiles use the
corrected absolute-step nuisance Jacobian. This changes no likelihood, noise model,
physical parameter, or synthetic observation.

Map coordinates D1 and D2 use each untreated morning reference state; treatment-induced
state drift does not move the plotted reference coordinate. They remain conditional on
the specified dose, schedule, boundary, pump and depth-contrast hypotheses.

Profile continuation correction (recorded numerical failure, not a data change):
ascending single-start nuisance fits produced chi2≈14 at the known Asimov truth,
revealing a wrong local minimum. Reject that profile for inference and retain it
as profile_likelihood_single_start.json. Final profiles visit the truth first,
continue outward in log-distance, and independently restart from the truth nuisance
parameters at each fixed value, using x_scale='jac'. Retain every trial and choose
the smallest converged objective. Require truth chi2<1e-6 and successful selected
optimizations before sealing. Multi-start is not a mathematical global-optimum proof.
Nominal D1 truth labels are preserved even where spectral labels disagree; additional
FIM points with agreement between both classifications provide a transparent crosscheck.

## v0.6 — Gate2R mechanism refinement (Phase3 frozen)

The v0.3 registry remains immutable. All new multipliers are uncertainty experiments,
not measured human/rabbit conversion factors. Main control labels use fixed-reference operator
sensitivities S_j=-d log(tau_eig1)/d log(j), holding the equilibrium state fixed after each +/-0.5%
coefficient perturbation. Signed S_B/(S_B+S_Ln) is reported without absolute values; S_Le and
negative sensitivities are retained. Cutoffs are .35/.65. Critical D1 values are
conditional on gP,gA and depth structure; a universal pi²/4 boundary is a hypothesis,
not an imposed diffusion eigenvalue identity for two nonlinear Robin membranes.

For constant b and prescribed Pi_before(x), Pi_after(x), inversion gives
Delta w(x)=log(Pi_before/Pi_after)/b. A cancels exactly. This conditional local
identity does not imply identical finite-time pressure fields when A changes:
B(w), geometry and boundary fluxes feed back on those fields. For variable b,
Delta w=log(Pi_before/Pi_after)/b(x). New b contrasts hold Pi(wr,x)=gamma exp(-wr),
wr=3.45, everywhere; b_ant=3*rho_b/(rho_b+2), b_post=3/(rho_b+2), with tanh width
.01 and N160. Thus the sharp-interface dry-reference mean b is one; smoothing has
exponentially small endpoint correction. A(x)=gamma exp((b(x)-1)wr) is derived
from the shared reference pressure, not independently tuned. The b experiment uses
rho_A=rho_k=1 throughout, gp=.6. Higher anterior b is a tangent-stiffness assumption.

Homogeneous v0.3 Pi_max=gamma=.241MPa at w=0. At the anterior interface the exact
boundary relation gives Pi_surface=p_load-pT+sigma*(Delta pi_open+u)+q0/Le.
Only in the zero-flux approximation does sigma*Delta pi_eff <=gamma-pA=.23833MPa
follow. This bound is not a necessary-and-sufficient transient failure criterion.
Heterogeneous amplitudes change the local Pi_max; finite q0/Le and half-cell
extrapolation matter. Inverse surface hydration failure alone is not evidence that
an interior control volume reached w=0 or B=0. Since B~w^4, dehydration reduces
conductivity continuously before any such limit. Report both local minimum and B
ratio; improved dose efficiency must be measured, not presumed.

Uncertainty-envelope alpha_Le, dose and half-life are explicitly labelled
PHYSIOLOGICAL_UNCERTAINTY_ENVELOPE; the numerical ranges are hypotheses, not
verified cross-species ratios. Cumulative linear pulses can exceed a single-pulse
bound. I_osm(60)=Le*sigma/Hs *sum_j A_j/lambda*(1-exp(-lambda*(3600-tj)))
is the 60-minute input exposure, not an exact state collapse theorem. Equal total
pulse amplitudes imply equal infinite-time exposure at fixed clearance, not equal
60-minute exposure. Absolute failure and response are retained.

Safe-dose sensitivity/FIM/Sobol uses S2 amplitude .10MPa, half-life1min. Four log
unknowns optionally include DeltaC_open, so CRLB is transformed to raw units.
Noise assumptions remain Gate2 independent CCT2um, asymmetry2sqrt5um,
extra2sqrt2um. Expected synthetic observations only. Sobol uses four independent
scrambles, N256 and nested128, Saltelli/Jansen estimators. Across-scramble SE is
sample SD/sqrt4; 95% intervals use Student t(df3). They quantify randomized-QMC
replication uncertainty with only four replicates, not rigorous finite-sample
coverage guarantees. Both replicate-wise and mean nested differences are retained;
no failed convergence threshold is hidden or converted into a passing assertion.

Ideal constant-coefficient Neumann/Robin slab: z tan(z)=Bi=H L/B, tau=H²/(B/Cepsilon*z²). At fixed geometry, S_L=2/(1+2z/sin(2z)), S_B=1-S_L. Half-control solves sin(2z)=2z/3, giving Bi=2.47554920; pi²/4=2.46740110 is the Dirichlet-limit eigenvalue factor, not exactly the half-control Bi. Both are near 2.5 in this special geometry. Our nonlinear, two-membrane heterogeneous model need not share this crossover.

## v0.7 — Gate3 dual-track cohort feasibility and independent hypoxia

Clinical PDFs absent: summary-only numeric intervals, no clinical curve coordinates.
CCT practical weak identifiability is an empirical conditional result, not a proven
structural nonidentifiability theorem: Gate2 FIM was full rank. History matching uses
512 seeded Latin-hypercube samples over gp[.25,.9], loguniform gk[.1,2],
DeltaC[3,8], equal-proportion discrete rho_b{1,2,3}. Fixed delta=.01,N160.
B-depth contrast is homogeneous for this scan to isolate b effects; rho_A=1.
Feasibility requires Hmorning560–700um and thinning4h31–58um. 560–700um is a
user-authorized screening envelope, not a source-verified prediction interval.
Only the latter31–58um is the registered 2019 prediction interval. Control classes
use exact fixed-operating-state eigen sensitivities .35/.65, no forced class balance.
Posterior loss fraction integrates true dry-coordinate posterior volumes at 0 and4h.
A 1D thickness solver cannot predict radius/Q changes; preferential posterior loss
is a qualitative consistency argument, not a quantitative curvature validation.

Counterfactuals are synthetic scenarios: select multiple approximately21um night
increments, compare S0/S1/S2 same eye, then perturb baseline with a different gp.
Different-eye natural recovery differences must not be subtracted from observed
13vs7um as identified causal effects. S1 times0/30min,S2 times0/12/24/36/48min are
conceptual only. Equal total pulse amplitude0.4MPa at half-life1min is compared at
0,24min or five pulses. AUC is extra-thickness integral0–4h in um*h. Decomposition
(five-single0)=(single24-single0)+(five-single24) is exact algebra; the residual
contains waveform, nonlinear conductivity and state timing, not pure isolated
self-choking causality. Model limitations must accompany fractional attributions.

Independent B: uniform lactate-equivalent field L, dL/dt=S-L/tau. During a synthetic
one-hour occluded/isotonic induction, S=A/tau gives L=A(1-exp(-t/tau)); after lens
removal S=0 and L=L0 exp(-t/tau). The load is subtracted in stromal potential,
not added to tear osmolarity. Occlusion uses the frozen closed membrane baseline;
this is not a verified lens protocol. For each tau=.5,1,1.5h a scalar effective A
is calibrated only to healthy7% edema (CALIBRATED_HYPOXIC_LOAD_ANCHOR). No tissue
constant changes. Detached recovery uses normal open boundaries plus retained L.
PRPH=100[1-exp(-k)] with k fitted to log positive simulated excess thickness over
0–4h (not clinical fitting). Healthy amplitudes transfer unchanged to M1/M3.
Forward scans test backscatter-related transport hypotheses; no backscatter-to-B
calibration or causal inference from R²=.44 is introduced.

Sobol: retain four sealed Gate2R seeds and append20261221..20261224, allN256,
independent scrambles.8-repeat means, SD/sqrt8 and t7 intervals; compare nested
N128 means. Strict mean target .015 is audited with raw discrepancies retained.
Clinical data have no role in these synthetic variance calculations. Publication
vector PDFs are explicitly requested figure exports, not a manuscript PDF.

Additional constructed baseline scenarios use DeltaC1.5/2/2.3/2.5mOsm (explicitly outside the cohort-scan3–8 range), fixedgk1,rhob2. A root sets virtualH615/626um by gp alone, not a patient parameter likelihood. All candidates are retained; the approximately21um night-increment candidate illustrates the counterfactual. It is not evidence of a unique clinical tissue parameter.

For synthetic B induction, occlusion is explicitly the isotonic closed-lid membrane condition, not an impermeable epithelial seal(q0=0). The7% anchor contains both loss of open osmotic drive and the added lactate-equivalent load. This modelling convention requires checking against the missing contact-lens methods before quantitative clinical interpretation.

## v0.7.1：Gate3R 临床协议修订（先验v0.3不变）

EDEMAS两次滴药在0/30min测量后进行；Cieplucha五次为0/5/10/15/20min，于晨起初始测量后开始。统一用精确分段事件积分，原S2均布60min接口继续作为历史概念协议，不改旧批次定义。Wacker缺氧诱导改为2h，健康锚改为9%，只校准外源负荷幅度，不修改组织先验。乳酸场均匀与清除0.5/1/1.5h仍是假设。Cieplucha615/626µm是入院基线，不能作为实测晨起目标；13/7µm是夜间增厚匹配后15/15眼非随机比较。Sobol扩样保持原概念协议与输入分布；N256失败记录永久保留，新嵌套512或1024仅检验扩样后的数值精度。

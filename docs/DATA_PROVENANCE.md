# Gate 0 数据溯源登记

审计日期：2026-12-16。初始工作区为空；没有本地 PDF、逐点 CSV 或既有参数表。本轮使用网络索引摘要和可访问的期刊摘要，未下载本地 PDF。以后收到 PDF 必须先用 MinerU 生成工作区内 Markdown 再分析。

## 状态语义

- CONFIRMED_FROM_SUMMARY：可来自本轮核查的出版摘要，也可来自用户明确给定的摘要；后者在 evidence_origin 中单独标记，不表示独立验证。
- LITERATURE_STANDARD：仅用于有明确出处的通用常数。本轮没有使用记忆中的水密度、温度、黏度或气体常数，故此类为零。
- NEEDS_PDF_VERIFICATION：原文系数、范围、物种、组织状态或单位未核实；value=null，禁止进入数值求解。
- PENDING_DIGITIZATION：无本地曲线 CSV；所有五项研究均处于此状态。汇总指标不转换成伪逐点序列。

## 来源与定位

|来源|本轮核查层级|用途及剩余问题|
|---|---|---|
|[Wacker 2016](https://doi.org/10.1167/iovs.16-20205)|索引摘要，IOVS 57:5060–5065|PRPH 和 R²；全文实验/回归细节待核实|
|[Fritz/Wacker 2019](https://pubmed.ncbi.nlm.nih.gov/31415734/)|PubMed 完整摘要|4h 预测区间、后表面变化；首作者为 Fritz|
|[Zander 2021](https://pubmed.ncbi.nlm.nih.gov/33892048/)|PubMed/期刊索引摘要|两组1h变化及差值CI；给药细节需全文|
|[Cieplucha](https://doi.org/10.1097/ICO.0000000000004041)|书目及索引记录|2026卷期可定位，在线日期有冲突；21/2/13/7 μm仅按用户摘要登记，非独立核实；非随机及基线厚度/视力混杂显式保留|
|[Agrawal 2024](https://doi.org/10.1016/j.mjafi.2022.06.014)|ScienceDirect 摘要|随机开放交叉，混合病因；2h组间渗透压滞留差及清除率缺失，保持null|
|[Vanone 2025](https://doi.org/10.1098/rsif.2025.0167)|书目、摘要；PMC正文后续请求触发反爬|仅锚定内皮机制；未核实表格，不能填整层膜参数或主动水通量|
|[Klyce & Russell 1979](https://doi.org/10.1113/jphysiol.1979.sp012841)|在 Vanone 索引参考文献中确认书目|干质量映射及本构系数需原表|
|[Leung et al. 2011](https://doi.org/10.1016/j.preteyeres.2011.07.001)|出版摘要/书目|支持缺氧、乳酸、输运框架；数值先验未核实|
|Fatt & Goldstick 1965；Hatami-Marbini / Dohlman|用户指定候选来源，尚未定位原始数值表|不能赋予系数、物种或不确定性；参数全部待核实|

parameters_prior.json 逐项保留未知物理先验、异质性与几何描述量，且标出用户定义的厚度验收闸值。未知不等于零。严格区分 k [m²]、k/μ [m²/(Pa s)] 和 Lp [m/(Pa s)]；旧文献可能使用其他水力系数，原文单位转换未完成前不得混合。

## 完整性与使用限制

临床指标使用有符号厚度变化：变薄记负，消肿幅度可在文字中记正。预测区间、均值置信区间和未知离散程度分别标记。PRPH 是指数恢复的每小时比例，不是泵通量。R²=0.44为多变量模型解释度。EDEMAS 未见组间差异不能推导高渗完全无物理效应。非随机强化给药结果不能解释为因果增益。

所有缺失数值及先验范围都须原文补齐，不能凭临床恢复时间倒推再声称来自文献。完成原文核验需记录表/页/式、物种、温度、边界条件、原单位、SI转换、提取者和日期；数字化曲线需保留图号、轴标定、误差和原始导出CSV。

## Gate 0R（2026-12-17）

输入扫描：papers/ 不存在，创建空目录；四类指定PDF全部缺失。缺件为 Leung 2011（DOI 10.1016/j.preteyeres.2011.07.001）、Vanone 2025（DOI 10.1098/rsif.2025.0167）、Klyce & Russell 1979（DOI 10.1113/jphysiol.1979.sp012841）、Cheng/Petsche 深度异质性原文（未提供完整书目，无法唯一确定篇目）。五篇临床PDF也未提供，曲线状态不变。

MinerU 可执行文件已确认存在于 <user-toolchain>/mineru；没有本地PDF，因此未启动转换、未产生伪解析日志。Europe PMC 初次搜索HTTP 503，重试取得 Vanone 官方全文XML，保存在 papers_md/vanone_xml.xml；结构化段落抽取为 vanone_official_xml.md。XML并非PDF，无需先以MinerU处理。API URL、返回长度及失败详情见 reports/gate0r_api_*.json。

Vanone 的 Qbar 取自 table 4 和 Discussion transendothelial water flux；2.4e−9到约1e−8的范围为模型基线与所引既有文献的量级比较，不是测量CI，不保证健康人适用。其他单细胞膜通透系数不移植为整层有效膜。

35°C水标准物性采用SDSU公开Table A-1的舍入值：ρw=994 kg/m³、μ=0.719 mPa s=7.19e−4 Pa s。网页搜索索引可核对35°C行，直接网页请求失败，精度仅按表格显示，不宣称IAPWS高精度计算。来源 https://apo.sdsu.edu/open_channel_hydraulics_appendix.php 。R采用NIST CODATA精确定义值，T=35+273.15=308.15 K为指定参考工况。SI换算函数明确区分 k、mobility=k/μ、Lp；测试包括cgs mobility到SI的10倍因子与膜cm/s/mmHg转换。标准值不填补物种/压力定义缺口。

后续定位结果：NCBI ESearch定位 Leung PMC4101817 与 Klyce PMC1280848，Europe PMC fullTextXML 均返回 HTTP 500；未取得两文的可分析全文。Leung请求：https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4101817/fullTextXML 。这些失败不表示文献不存在或没有任何开放版本，只表示本轮所尝试官方端点不可用。没有从其摘要推定压力模型或本构系数。

## Gate 0R2（本地原文到库后，覆盖此前缺件结论）

五篇PDF已到库，身份及哈希见reports/intake/verified_papers.json。MinerU新版本应使用mineru-kit parse而非旧文档的mineru -p；basic引擎本地两页试验成功后，统一全文解析至papers_md/mineru_full/。完整命令/日志见reports/gate0r2/mineru_full.log。早先pypdf全文回退仅作对照；原文分析以成功生成的MinerU Markdown为主。由其生成的*_text_view.md只移除内嵌base64图像，保留文本与表格，原始Markdown未修改。

已确认Leung是human cornea模型，膜系数等沿用早期兔角膜研究，其来源层级不得误写为全部直接人眼实验。Klyce是兔实验，参数化章节提供物种与35°C温度。Leung开眼模型温度35°C，与本项目标准水物性温度一致。

关键定位：Leung PDFp4/印刷p474 Tables1–4（几何、ρd、γ、膜参数及原生B(w)）；PDFp16/印刷p486 A1–A8（干坐标、压力、本构及产水）；PDFp12/印刷p482 §4.9（文字汇总泵出约12 μL/cm²/h、净向泪液约1 μL/cm²/h）；Klyce PDFp6–7 Eq2e/f（吸液压力），PDFp9/印刷p115（cgs γ等）。γ的Pa与cgs两来源相差10倍，已保留两原值，未自行判定勘误。Leung Table4和§4.9还作原PDF页面图像核对，分别保存于reports/gate0r2/leung_table_page4.png与leung_flux_page12.png，避免将μL误读成mL。

parameters_prior.json顶层参数登记原值、SI、公式、定位、物种和温度；source_membrane_coefficients保留逐离子σ。k_ref=μc wr^4是B=cw^4到现有归一化API的精确代数转换，不是拟合。n不适用于指数族，不填造幂律指数。canonical pump、sigma_epi/endo的null现在表示不能从原生多离子模型唯一压缩成独立水泵与单σ，不再是缺少PDF。已有verification_status枚举没有“本构映射不适用”类别，这些条目保留NEEDS_PDF_VERIFICATION兼容旧schema，并在reason和source_model_requirements明确结构阻塞；不能把它们计成仍未读取文献。

308 mOsM开眼边界由Leung§4.10和Appendix A11正文明确指定；Table1 open/closed顺序及§4.11的300 mOsM算例需要区分。没有把总渗透浓度当成逐离子加权膜压力，也没有取σNa替代σB。离子泵单位mol/(m²s)，没有转换成独立水通量。

H1唯一来源锁定Cheng2015 DOI10.1098/rsif.2015.0241和Petsche2012 DOI10.1167/iovs.11-8611。Petsche的深度剪切模量是剪切测试量，不能直接赋予膨胀压或渗透率深度比；Cheng胶原膨胀耦合不等于已给一维分段k(w)比值。H1的PENDING_HETERO_PRIOR表示物理映射未确定，并非文献缺件。五项临床曲线继续PENDING_DIGITIZATION，没有提取或编造时间点。

## Gate 0R3 单位修订与有效闭合批准（现行口径）

此前B换算确有量纲错误：cm²/(dyn s)不能转换成具有额外长度平方的m²/(Pa s)。Darcy传导率所需单位是cm⁴/(dyn s)，换算因子1e−3。因此活跃B从8.63e−14 w⁴改为8.63e−18 w⁴，修正10⁴倍。原文Leung该表为Table3，Table4是常数表；已有页面核对图及MinerU标签记录cm²，Klyce参数页也提取为cm²。不能据这些材料宣布“原页印了4，纯OCR错读”，本轮记录为维度纠正与人工批准的单位解释；未取得出版商勘误。旧错误值保存在reports/gate0r3/parameters_prior_before.json及参数audit_original，旧报告不回改。

活跃γ依人工批准锁定Klyce2.41e6 dyn/cm²=2.41e5 Pa。w=3.45的57.385mmHg是公式代入校核，不是新增实验点；LeungTable4字面2.41e6 Pa完整保存在a_ant/a_post.audit_original_leung，标为RECORDED_UNIT_DISCREPANCY_10X。

主动水泵现按批准降阶使用Leung§4.9文字12 μL/(cm²h)，不再试图从离子摩尔泵任意换算；Vanone仍独立对照。上皮Na/Cl反射系数来自Leung Table2（用户任务写Table4，但原文位置是Table2），均为0.79；独立结果保存于steady_state_diagnostics.json的sigma_Cl_boundary_sensitivity。原有逐物种参数保留，不求平均。

Gate0R2结构阻塞仅对effective_closure.id=approved_v0.3的已批准闭合解除；原生多离子复现入口仍会阻断。H0病例是批准的跨来源降阶有效基线，不能表述为未改动Leung全模型的复现。临床曲线状态与H1未变；没有时间曲线数字化、拟合、反演、瞬态模拟。

## Gate 2 v0.5 provenance boundary (2026-12-17)

`parameters_prior.json` remains identical to the Gate 1 sealed reference. The
strain-storage correction is an analytic interpretation of geometry, not a physical
prior change. Historical numerical time scales remain in archived Gate0/Gate1 reports
and are explicitly superseded by v0.5 physical scales and legacy-labelled comparison.

All gP/gk/gA multipliers, rho_A/rho_k contrasts, transition widths, clearance rates,
pulse amplitudes, dose timings, detectability limits and observation noise assumptions
in Gate 2 are study-design inputs. They must not be assigned a literature-confirmed
material-prior status. See `data/phase2_study_design.json` and MODEL_SPEC v0.5.
No transverse shear modulus from Petsche or Cheng is converted into osmotic amplitude
or Darcy mobility. The clinical registry and all five PENDING_DIGITIZATION flags
are unchanged. Cieplucha effect summaries remain user-summary evidence with
nonrandomized/baseline-confounding limitations, not independent causal calibration.

The only new external physical-reference datum is NaCl molar mass 58.443g/mol,
verified 2026-12-17 from [NIST Chemistry WebBook](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7647145).
Five-percent w/v, ideal van't Hoff factor 2 and instantaneous ideal volume mixing
are modelling assumptions. Derived retained-volume fractions and stock excess
pressure are recorded; they are not measured tear volumes or clearance estimates.
The 0.03–0.3min clearance extension is explicitly nonvalidated seconds-scale
exploration added after the requested 1–60min range showed >5um response at every
valid point. Primary results remain archived separately. No experimental coordinates
or clinical fitted parameters were generated.

## Gate2R assumptions
See data/gate2r_study_design.json. Alpha_Le, b-depth contrast, dose and clearance ranges are authorized sensitivity assumptions, not extracted species constants. No new clinical points, human/rabbit conversion claims or empirical calibration were introduced. Frozen parameters_prior.json retains the Gate1/2 SHA256.

## Gate3 clinical evidence audit
No local clinical PDFs found; MinerU conversion not applicable to missing inputs. All five curve statuses remain PENDING_DIGITIZATION. Baseline615/626um is user-summary evidence, mean/median and dispersion unverified. No exact instillation times are asserted. Full inventory:reports/phase3/pdf_intake.json. Clinical reference lines in figures are summary statistics, not patient observations or digitized trajectories.


## Gate3R 临床原文补审

五篇全文已入库。精确协议见 clinical_benchmarks.json verified_protocol。Cieplucha 的615/626µm是入院中位厚度，并非晨起厚度；13vs7µm来自按夜间增厚匹配后的15/15眼，采用患者随机截距LMM。匹配仍不能排除未测混杂，不能宣称因果治疗增益。原Gate3以615/626构造晨起基线需降为纯假设反事实。滴药0/5/10/15/20min；EDEMAS0/30min测量后滴药并短暂封闭泪道。Wacker2h诱导、约9%增厚。曲线仍PENDING_DIGITIZATION，清除率不由稀疏渗透压点反演。

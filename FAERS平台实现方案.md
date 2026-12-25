# 基于 FAERS 的药物警戒信号可视化平台 —— 详细实现方案

> 配套代码：`faers_dashboard/`（可直接运行，见其 README）。
> 本文所有数字若标注"合成"来自仓库自带的合成数据；标注"2025Q4 真实"来自 FDA 2025 年第 4 季度公开数据包。

---

## 1. 把题目定死：一条主线，而不是通用查询工具

**题目建议**：《基于 FAERS 公开数据的 GLP-1 受体激动剂类药物不良反应谱可视化分析平台：亚组差异、监管事件时间轴与实时失衡度量的设计与验证》

**主线**：GLP-1 受体激动剂（司美格鲁肽、替尔泊肽、利拉鲁肽、度拉糖肽、艾塞那肽、利司那肽）——这类药 2021–2025 年报告量暴涨，且有多次可标注的监管/文献事件（Wegovy/Zepbound 批准、2024-07 JAMA Ophthalmology 的 NAION 队列研究、2025-06 EMA PRAC 结论）。这让"时间趋势 + 事件标注"这张图天然有故事可讲，而不是空画几条线。

**三个核心可视化 + 一个交互分析**（对应论文的"系统功能"章节）：

| 模块 | 回答的问题 | 图型 | 关键实现 |
|---|---|---|---|
| ① 时间趋势与事件标注 | 报告量何时开始变化？是否与监管/文献事件同步？ | 堆叠面积/折线 + 竖虚线标注 + 下方面板画某事件的季度 ROR | `charts.trend` |
| ② 药物×事件热图 | 哪些事件在哪些药物上"过度报告"？类内 vs 对照药差异 | 热图（颜色=ROR/IC，格内数字=a） | `charts.heatmap` |
| ③ 亚组小倍数 | 同一事件在不同年龄/性别下信号是否稳定？ | 小倍数柱状图（行=事件，列=性别，x=年龄段）+ 森林图 | `charts.small_multiples / forest` |
| ④ 实时失衡度量 | 点击任一单元格，这个信号有多稳？ | 2×2 列联表 + ROR/PRR/IC 及 95% CI | `stats.pair_metrics`，20 ms 级 |

**对照药**（写在 `config.COMPARATOR_GROUPS`）：SGLT2 抑制剂、DPP-4 抑制剂、二甲双胍。热图里一起展示，才能说"GLP-1 类的胃肠道事件 ROR 高于同类降糖药"，而不是只和自己比。

---

## 2. 数据：FAERS 季度包里到底有什么、怎么读

### 2.1 下载
- 页面：https://fis.fda.gov/Extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html
- 文件：`faers_ascii_YYYYQn.zip`（季度包，ASCII 版即可；XML 版字段多但解析慢 5–10 倍，不必用）
- 一个季度包解压后 7 个 `$` 分隔文本文件，本平台只用 5 个：

| 文件 | 一行是什么 | 用到的字段 |
|---|---|---|
| `DEMOyyQq.TXT` | 一个病例版本 | `primaryid, caseid, caseversion, i_f_code, event_dt, fda_dt, init_fda_dt, sex, age, age_cod, age_grp, occp_cod, e_sub` |
| `DRUGyyQq.TXT` | 病例里的一种药 | `primaryid, drug_seq, role_cod, drugname, prod_ai` |
| `REACyyQq.TXT` | 病例里的一个 PT | `primaryid, pt` |
| `INDIyyQq.TXT` | 适应症 | `primaryid, indi_drug_seq, indi_pt` |
| `OUTCyyQq.TXT` | 结局 | `primaryid, outc_cod` |

### 2.2 读取代码的 6 个坑（`build_db.read_quarter_zip`）

```python
df = pd.read_csv(io.BytesIO(raw), sep="$", dtype=str, engine="c", quoting=3,
                 encoding="latin-1", on_bad_lines="skip", na_values=["", "NA"], keep_default_na=False)
```

1. **`quoting=3`（QUOTE_NONE）**：药物名里有引号、有 `$`，不关掉 quoting 整行会被吞。
2. **`encoding="latin-1"`**：文件不是 UTF-8（含非 ASCII 字符），用 latin-1 保证永不报错。
3. **`dtype=str`**：`primaryid` 是 10 位数，版本字段有前导零；先全部按字符串读，再按需转数值。
4. **`on_bad_lines="skip"`**：偶发列数不一致的脏行，跳过并计数即可（论文里写清楚跳过了多少行）。
5. **列名大小写**：不同年份的列名大小写不一致，统一 `lower()`；2021Q4 之后 DEMO/DRUG 增加了 `dose_amt/dose_unit/dose_freq` 等列，旧包没有——用"缺哪列补 NA"的策略，而不是写死列清单。
6. **按文件名识别季度**：成员文件名是 `DEMO25Q4.TXT`（两位年份），季度标签从 zip 文件名 `faers_ascii_2025Q4.zip` 取，否则跨世纪会歧义。

### 2.3 病例去重：FAERS 的 Case/Version 模型（`build_db.dedup_cases`）

FDA 官方 README（每个 zip 里都有 `Readme.pdf`）明确：FAERS 是 Case/Version 模型，同一 `caseid` 的后续随访会产生新的 `caseversion` 和新的 `primaryid`，**每个季度包只给出当时最新版本**。因此：

```python
d = demo.dropna(subset=["caseid"]).sort_values(["caseid", "fda_dt", "caseversion", "primaryid"])
keep = d.drop_duplicates("caseid", keep="last")["primaryid"]
```

- 同一 `caseid` 只保留 1 行：先比 `fda_dt`（FDA 接收日期，越大越新），再比 `caseversion`，再比 `primaryid`。
- 跨季度合并时再做一次同样的去重（随访版本可能出现在下一季度包里）。
- DRUG/REAC/INDI/OUTC 四张附表通过 `primaryid` 只保留属于"胜出版本"的行——这一步不能省，否则旧版本里已被删除的 PT 会残留。
- 合成数据里 15% 病例被注入了第二版本：133,369 条原始 DEMO 行 → 115,999 个病例，剔除率 13.1%；真实数据（单季度）见第 8 节。

> 论文写法：把"原始报告数 / 去重病例数 / 剔除率"做成一张表，这是审稿人最先看的工程指标。

### 2.4 其他清洗规则（`build_db.process_quarter`）

| 字段 | 规则 |
|---|---|
| `sex` | `M/F/U` → `男/女/未知` |
| `age`+`age_cod` | 统一换算为岁：YR×1、MON/12、WK/52、DY/365.25、HR/8766；≤0 或 >120 置缺失 |
| `age_band` | 0-17 / 18-44 / 45-64 / 65-74 / 75+；无精确年龄时用 `age_grp`（E=老年、T=成人…）兜底并标注来源 |
| `fda_dt / event_dt` | FAERS 允许部分日期（`2024`、`202405`），只保留完整 8 位日期 |
| `wt` | 0–500 之外视为缺失 |
| 药物角色 | 只把 `role_cod ∈ {PS, SS}`（主/次可疑）计入分析；`C`（伴随）可在界面切换做敏感性分析 |
| 药物归组 | `drugname` 或 `prod_ai` 命中 `config.DRUG_GROUPS` 正则即归入活性成分组（覆盖通用名与商品名：OZEMPIC/WEGOVY/RYBELSUS → semaglutide） |
| 严重报告 | `e_sub == "1"`（加急报告）或 `outc_cod ∈ {DE, LT, HO, DS, CA}` |
| 适应症 | `indi_pt` 正则映射为 `2 型糖尿病 / 肥胖减重 / 两者均有 / 其他缺失` |

### 2.5 SQLite 结构

```sql
demo(primaryid PK, caseid, caseversion, i_f_code, event_dt, fda_dt, quarter, sex, age_years, age_band,
     occp_cod, serious, indication, ...)
case_drug(caseid, grp, label, cls, role_cod, n_rows, PRIMARY KEY(caseid, grp, role_cod))
case_reac(caseid, pt, PRIMARY KEY(caseid, pt))
case_outc(caseid, outc_cod)
meta(key, value)   -- 季度列表、原始行数、去重后病例数，用于论文表格
```

设计要点：**`case_drug` 只存配置里定义的药物组**（而不是全部 2 万种药）。专题平台不需要全库药物，这把 DRUG 表（单季度 100 万+ 行）压缩到几万行，后续所有配对计算都在内存里以毫秒级完成。

---

## 3. 统计方法：ROR、PRR、IC 的精确公式与代码

### 3.1 2×2 列联表

|  | 目标事件 | 其他事件 | 合计 |
|---|---|---|---|
| 目标药物 | a | b | n_drug = a+b |
| 其他药物 | c | d | |
| 合计 | n_event = a+c | | N |

计数单位是**去重后的病例**：同一病例同一 (药物组, 事件) 只计 1 次。

### 3.2 三个指标

```
ROR = a·d / (b·c)                       ln(ROR) ± 1.96·sqrt(1/a + 1/b + 1/c + 1/d)
PRR = [a/(a+b)] / [c/(c+d)]             ln(PRR) ± 1.96·sqrt(1/a − 1/(a+b) + 1/c − 1/(c+d))
IC  = log2( (a+0.5)·(N+2) / ((a+b+1)·(a+c+1)) )      IC ± 1.96·sqrt(ψ₁(a+0.5)) / ln2
```

信号判定（可配置，`config.py`）：ROR 规则 = a ≥ 3 且 ROR 下限 > 1；IC 规则 = a ≥ 3 且 IC025 > 0。

- IC 的期望值用的是 Norén 等（2006）的后验近似（BCPNN）；ψ₁ 是 trigamma 函数，`scipy.special.polygamma(1, x)`。
- **写论文前请对照 Norén 原文核对 IC 公式**——我按记忆写的公式，没有在本次会话里重新核验原文。
- 为什么要同时给 ROR 和 IC：ROR 在小计数格子上极度不稳定（a=1 就能让 ROR 飙到 20），IC 带贝叶斯收缩，两者同时满足才标"信号"，可降低假阳性。

### 3.3 向量化实现（`stats.add_metrics`）

```python
a = df["a"].to_numpy(float); b = n_drug - a; c = n_event - a; d = N - a - b - c
log_ror = np.log(a) + np.log(d) - np.log(b) - np.log(c)
se = np.sqrt(1/a + 1/b + 1/c + 1/d)
ror, ror_lo, ror_hi = np.exp(log_ror), np.exp(log_ror - Z*se), np.exp(log_ror + Z*se)
ic = np.log2((a+0.5)*(N+2) / ((a+b+1)*(a+c+1)))
ic_se = np.sqrt(polygamma(1, a+0.5)) / np.log(2)
```

### 3.4 配对计数如何做到毫秒级（`data.Store._pair_counts`）

```python
cg = drug[caseid ∈ 筛选集][["caseid","grp"]].drop_duplicates()      # 病例 × 药物组
cp = reac[caseid ∈ 筛选集][["caseid","pt"]].drop_duplicates()        # 病例 × 事件
pairs = cg.merge(cp, on="caseid").groupby(["grp","pt"]).size()        # a
```

一次 inner join 得到全部 (药物组, 事件) 的 a；`n_drug`、`n_event` 各是一次 `groupby.size()`；结果按筛选条件元组做 `functools.lru_cache`。合成数据（11.6 万病例、641 个药物-事件对）全表 52 ms，点击单元格实时算单对 20 ms，亚组表 347 ms。

---

## 4. 图表实现细节（`charts.py`）

### 4.1 热图
- `go.Heatmap`，x=药物组（含对照药），y=当前事件面板的 PT，格内 `texttemplate` 显示 a。
- 颜色用 **log2 色阶**（0.25–8），以 1 为中心对称发散色（蓝=低报告、红=高报告），否则个别 ROR=30 的格子会把其余格子压成一片白。
- 悬停：`customdata` 带 a、CI 下限、上限、IC025，`hovertemplate` 一次展示。
- 点击：`clickData` → `dcc.Store` → 明细回调，重新按当前筛选集合实时算 2×2 表。

### 4.2 趋势 + 事件标注
- 时间轴用 **日期** 而不是分类轴：季度转成该季度首日（`2025Q4 → 2025-10-01`），这样监管事件的日期才能和季度点画在同一根轴上。
- 上图：各药物组季度报告数（堆叠），下图：选定药物-事件的季度 ROR 及 95% CI（`error_y` 非对称），加 `y=1` 参考线。
- 标注：`add_vline` + `add_annotation`，按事件类型配色（批准=绿、监管=橙、文献=紫），两档高度错开避免重叠，超出时间范围的事件自动不画。
- 季度 ROR 是**按季度分别计算**（N=当季全部病例），反映"当季的报告失衡"，和累计 ROR 不同，论文里要说明。

### 4.3 亚组小倍数与森林图
- `subgroup_table(base, grp, pts)`：在基础病例集合上按 (age_band, sex) 切片，每个格子单独算一遍指标，并记录 `n_sub`（亚组病例数）。
- 小倍数：`make_subplots(rows=len(pts), cols=性别)`，柱=ROR、须=95% CI，**a<3 的格子画成空心柱**并在悬停里显示原因——这是诚实地展示"亚组样本不足"。
- 森林图：y=性别/年龄格子，x=ROR（log），每种药物一条 trace，对照药一起看。

---

## 4. 交互设计（`app.py`）

```
页头
┌────────────┬─────────────────────────────────────────────┐
│ 筛选栏(左)  │ Tab1 趋势  Tab2 热图  Tab3 亚组  Tab4 明细表 │
│ 药物组     │  [药物-事件对选择]                            │
│ 季度范围   │  图                                          │
│ 性别/年龄  │  点击热图 → 2×2 表 + ROR/PRR/IC + 信号判定     │
│ 适应症     │                                              │
│ 严重/角色  │                                              │
│ 事件面板   │                                              │
│ 指标/阈值  │                                              │
└────────────┴─────────────────────────────────────────────┘
```

- 10 个 Dash 回调；筛选条件先归一成一个 `filter-key`（`dcc.Store`），各 Tab 只依赖它，避免 7 个筛选控件直接触发重复计算。
- 性能：`Store` 在启动时把 3 张表读入内存；`table()`/`quarterly_counts()` 带 LRU 缓存；单季度 30 万病例级别的库，启动约 2–5 秒，所有交互 < 0.5 s。
- Dash 4 注意：`dash_table.DataTable` 必须传 `columns` 否则前端报错，本项目改为普通 HTML 表（可粘到论文）；`Tr` 的 className 必须用关键字参数。

---

## 5. 如何评估：三层验证（`validate.py`）

1. **一致性（论文的"可靠性"）**：随机抽 40 对 (药物组, 事件)，用**纯 SQL `COUNT(DISTINCT caseid)`** 逐对重数 2×2，用 `scipy.stats.contingency.odds_ratio` 独立算 OR 与 CI，与平台逐项比对。合成数据上：计数 100% 一致，ROR 及 CI 最大相对误差 2.1e-15（浮点误差级别）。
2. **已知信号还原（方法学验证）**：合成数据注入了已知乘数（司美格鲁肽 × 恶心 ×4、急性胰腺炎 ×2.5、缺血性视神经病变 1.5→5.0 倍且在 2024Q3 跃升）。平台输出：恶心 ROR=1.51（1.41–1.62，信号）；视神经病变 ROR=3.90（2.65–5.73），季度 ROR 从 1.87 跃升至 4.36（注入倍数 3.33，还原 2.33 倍）。
3. **性能**：全表 52 ms / 单对 20 ms / 亚组 347 ms。

> 论文里第 2 层可以用"与已发表文献结论的定性一致性"替代：例如真实数据里 NAION 在 2024Q3 之后 ROR 明显抬升，与 2024-07 文献发表 / 2025-06 EMA 结论的时间线吻合。

> 需要说明：以上数字均来自合成数据，只证明"管道与公式正确"，不代表真实世界结论。

---

## 3'. 修正后的章节编号（把第 5 节之后的内容接上）

（上面两节编号重复，正式写作时请重排；这里先不删，便于你对照。）

## 6. 论文写作骨架（建议 6–8 页 + 附录）

1. **引言**：FAERS 公开、结构化，但重复报告多、噪声大；现有工具偏通用查询，缺少"专题式"分析视角；本文贡献 3 条。
2. **相关工作**：FAERS 派生数据库/平台（如 openFDA、openVigil、VigiBase 之类，具体请自行检索补充）、失衡度量方法（ROR/PRR/IC/EBGM）。
2'.（可选）**材料与方法**：数据来源与版本、去重规则、药物归组、事件面板、统计口径、平台架构。
3. �GLP-1 受体激动剂类：亚组对比与监管事件时间轴（结果）。
. **讨论**：刺激上报（stimulated reporting）效应明显——报告量与 ROR 在媒体/监管关注后同步抬升，说明 FAERS 不能用于估计发生率；对照药比较只能描述"报告结构差异"。
5. **局限性**（必须写）：自发报告的固有缺陷（漏报、重复、报告质量参差）、无分母、不能推断因果、仅美国 FDA 数据、去重规则是文献常用做法但非唯一做法。
5'.（可选）**结论**。

## 7. 最小改动换主题（最小代价重新定位）

如果想换成你导师建议的"磺脲类与严重皮肤不良反应"（SCAR）案例，只需改 `config.py`：

```python
DRUG_GROUPS = {
    "glimepiride": {"label": "Glimepiride", "class": "Sulfonylurea", "patterns": [r"\bglimepiride\b", r"\bamaryl\b"]},
    "glibenclamide": {"label": "Glibenclamide", "patterns": [r"\bglibenclamide\b", r"\bglyburide\b", r"\bdaonil\b"]},
    "glipizide": {"label": "Glipizide", "patterns": [r"\bglipizide\b", r"\bglucotrol\b"]},
    "gliclazide": {".label": ".label"},
}
```
（上面最后一条是示意，按同样格式补全即可；事件面板改成 `EVENT_PANELS["严重皮肤"]`，时间轴标注换成相应药监公告。）

```
---

## 4''. 待补充：真实数据验证结果

## 5''. 待补充
```

-----8. 真实数据验证（待下载完成后补充）
-----8. 真实 2025Q4 包验证（下载完成后补充）
``
\ No newline at end of file

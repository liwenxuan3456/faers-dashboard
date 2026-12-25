# FAERS 药物警戒信号可视化平台
 
专题：GLP-1 受体激动剂类药物（司美格鲁肽等）的不良反应谱——亚组对比、监管事件时间轴、实时 ROR/PRR/IC。
 
## 安装与运行
 
```bash
pip install -r requirements.txt            # pandas numpy scipy plotly dash

# 以下命令在上级目录（如 C:\Users\悬\Desktop）执行；也可在 faers_dashboard 内直接 python app.py

# 0) 单元测试（8 个，含手工算例）
python -m unittest faers_dashboard.test_stats -v
 
# 1) 合成数据演示（无需下载，约 30 秒）
python -m faers_dashboard.make_synthetic --out data/synthetic_raw
python -m faers_dashboard.build_db --raw-dir data/synthetic_raw --db data/synthetic.db
python -m faers_dashboard.validate --db data/synthetic.db     # 一致性 / 已知信号还原 / 性能
python -m faers_dashboard.app --db data/synthetic.db          # http://127.0.0.1:8050
 
# 2) 真实数据
#    从 https://fis.fda.gov/Extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html 下载 faers_ascii_YYYYQn.zip 到 data/raw/
python -m faers_dashboard.build_db --raw-dir data/raw --db data/faers.db
# 校准 config.py 里的 PT 拼写：可直接查询 SQLite 的 case_reac.pt 表
python -m faers_dashboard.validate --db data/faers.db
python -m faers_dashboard.app --db data/faers.db
```
 
## 目录
 
| 文件 | 作用 |
|---|---|
| `faers_dashboard/config.py` | 研究口径：药物分组正则、事件面板、事件簇、适应症分组、时间轴标注、统计阈值 |
| `faers_dashboard/build_db.py` | ETL：读取 `$` 分隔 ASCII -> 清洗 -> 病例去重 -> SQLite |
| `faers_dashboard/stats.py` | ROR / PRR / IC 及置信区间（向量化 + 单对实时计算） |
| `faers_dashboard/data.py` | 数据访问层：病例筛选、配对计数、亚组、季度趋势，LRU 缓存 |
| `faers_dashboard/charts.py` | 热图、趋势+事件标注、小倍数、森林图 |
| `faers_dashboard/app.py` | Dash 应用（4 个 Tab，10 个回调） |
| `faers_dashboard/validate.py` | 平台 vs 纯 SQL + scipy 独立实现的一致性验证 |
| `faers_dashboard/make_synthetic.py` | 生成带已知注入信号的 FAERS 形状合成数据 |
| `smoke_test.py` | 无浏览器冒烟测试（直接调用回调端点） |
| `test_stats.py` | 单元测试 |
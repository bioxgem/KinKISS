# KinKISS Type 1 vs Type 2 散布圖工具（kinkiss_type_scatter.py）

給一張 **SS 表**，畫出每個 cluster 的 Type 1 / Type 2 陽性占比散布圖（一個點 = 一個 cluster）。輸出 SVG。

## 怎麼讀這張圖
- x = 該 cluster 裡所有 SS 的 **Type-2 陽性數相加 ÷ N2**（%）；y = **Type-1 陽性數相加 ÷ N1**（%）
- 虛線 y = x：落在線下方 = 這群的 SS 比較常從 Type 2 化合物萃取出來，線上方 = 比較常來自 Type 1
- 顏色 = cluster 裡的 SS 來自哪些模型：橘 = 只有 all 模型（3）、藍 = 含 type1 模型（1 或 1+3）、綠 = 含 type2 模型（2 或 2+3）、灰 = 同時含 type1 與 type2
- 左圖全範圍（虛線方框 = 放大區）、右圖放大左下角
- 同一個化合物被同群的多個 SS 命中會重複計數，所以占比可能超過 100 %（圖下有註腳）

## 安裝
Python ≥ 3.9：`pip install -r requirements.txt`

## 最小用法
```bash
python kinkiss_type_scatter.py --ss-table per_SS.xlsx --n-type1 1975 --n-type2 222 --out figure.svg
```
內附範例：`./run_example.sh`，結果在 `example/expected_output/`（與原本的圖相同：143 群、畫 137 群、放大區 128 群）。

## 輸入：SS 表（.xlsx / .csv / .tsv）
**每一列 = 一個 SS。**

| 欄位 | 說明 | 別名 |
|---|---|---|
| `smiles` | SS 的 SMILES（只用來計數） | ss_smiles, rationale_smiles |
| `cluster` | 群編號（整數） | cluster_id |
| `tag` | 這個 SS 來自哪個模型：1 = type1、2 = type2、3 = all | tag_type_model |
| `t1` | 這個 SS 的 Type-1 陽性數 | type1_pos, type1_positive |
| `t2` | 這個 SS 的 Type-2 陽性數 | type2_pos, type2_positive |

三個模型的陽性定義不同，**`t1` / `t2` 要在餵進來之前算好**（工具不做這一步）：
- all 模型：pos = type1 + type2，要拆成 type1 / type2 兩個數
- type1 模型：pos = type1，neg = type2 → t1 = MCTS_positive、t2 = MCTS_negative
- type2 模型：pos = type2，neg = type1 → t2 = MCTS_positive、t1 = MCTS_negative

範例見 `example/example_per_SS_869.xlsx`（`src` 欄只是備註來源，工具不讀）。

## 參數
| 參數 | 預設 | 說明 |
|---|---|---|
| `--ss-table` | （必填） | SS 表 |
| `--n-type1` | （必填） | y 軸分母，Type 1 化合物總數（例 1975） |
| `--n-type2` | （必填） | x 軸分母，Type 2 化合物總數（例 222） |
| `--out` | （必填） | 輸出 `.svg` |
| `--sheet` | 第一頁 | xlsx 分頁名稱 |
| `--title` | 自動 | 圖標題 |
| `--show-mixed` | 關 | 也畫同時含 type1 與 type2 的群（灰點） |
| `--xlim` / `--ylim` | 依資料自動 | 左圖座標上限 |
| `--zoom` | 自動 | 放大區上限，格式 `x,y`，例如 `10,12` |

## 輸出
- `<out>.svg`：圖（文字保留為可編輯文字）
- `<out 檔名>_data.xlsx`：`per_cluster` 分頁，每群的 SS 數、type1 / type2 陽性總數、占比、tag、顏色分組

## 限制（請讀）
- **預設不畫同時含 type1 與 type2 SS 的群**（灰點），圖下註腳會寫出有幾群沒畫；要畫加 `--show-mixed`。
- **標籤用貪婪擺放，擠不下的不標**（寧缺勿疊），終端機會顯示標了幾個；所有群的數字都在 xlsx 裡。
- 自動的座標範圍與放大區只是依資料給的合理預設；要和既有的圖完全一致請用 `--xlim --ylim --zoom` 指定。
- 本工具包只畫圖，不包含 SS 的產生、分群或 t1 / t2 的計算。

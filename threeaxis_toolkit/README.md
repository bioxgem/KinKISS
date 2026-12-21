# KinKISS 三軸圖工具（kinkiss_3axis.py）

給一張 **SS 表** 和一個放 **PDB 檔** 的資料夾，畫出每個 cluster 在三個激酶口袋區域
**ATP1-2 / ATP4-5 / HAP1-3** 的位置，以及它在該區域有氫鍵的觀測比例。輸出 SVG。

## 一句話怎麼讀這張圖
- 一個圓 = 一個 cluster（圓裡的數字 = cluster 編號）；**所有 cluster 一律畫成同樣大小的圓**
- 離圓心的距離 = 該 cluster 所有 (SS × 結構) 觀測，到該區域 anchor 的距離**中位數**（Å）
- 虛線圓 = 3 Å，判定「在該區域」的門檻（0–3 Å 佔半徑 62%，外圈壓縮）
- 顏色 = 該 cluster 在這個區域「有氫鍵」的觀測佔比：紅 > 75 %、淡紅 50–75 %、灰 25–50 %、淡藍 10–25 %、藍 < 10 %

## 安裝
Python ≥ 3.9。

```bash
pip install -r requirements.txt
```

## 最小用法

```bash
python kinkiss_3axis.py --ss-table my_ss.xlsx --pdb-dir pdb_files/ --out figure.svg
```

內附範例（不用連網）：`./run_example.sh`，結果在 `example/expected_output/`。

## 輸入：SS 表（.xlsx / .csv / .tsv）
**每一列 = 一個 (SS × 結構) 觀測**。

| 欄位 | 說明 | 別名 |
|---|---|---|
| `cluster` | cluster 編號（整數） | cluster_id |
| `ss_smiles` | SS 的 SMILES | rationale_smiles, smiles |
| `pdb` | PDB ID（4 碼） | pdb_id |
| `ligand_id` | 該結構裡配體的 3 碼 HET code（如 `0SS`） | compound_id, het_code |
| `ligand_smiles` | 這個配體**完整分子**的 SMILES | compound_smiles |
| `chain` | （選填）偏好的蛋白鏈 | pdb_chain |

範例見 `example/example_35SS_ss_table.xlsx`。

## 輸入：PDB 檔
`--pdb-dir` 資料夾裡放 `<pdb id>.cif`（或 `.pdb`、`.ent`），檔名大小寫不拘，例如 `1iep.cif`。
缺的檔案可加 `--download` 讓工具自動從 RCSB 抓 mmCIF 存進這個資料夾（預設不下載）。

## 所有參數

| 參數 | 預設 | 說明 |
|---|---|---|
| `--ss-table` | （必填） | SS 表 |
| `--pdb-dir` | （必填） | PDB 檔資料夾 |
| `--out` | （必填） | 輸出 `.svg` |
| `--sheet` | 第一頁 | xlsx 的分頁名稱 |
| `--title` | `N SS → K clusters` | 圖標題 |
| `--gate` | 3.0 | 「在該區域」的距離門檻（Å） |
| `--levels` | 0.75,0.5,0.25,0.10 | 氫鍵比例分五級的四個切點（由高到低） |
| `--cache-dir` | `<輸出資料夾>/pdbe_cache` | PDBe 氫鍵快取 |
| `--offline` | 關 | 不連網，只用快取 |
| `--download` | 關 | PDB 檔缺的話從 RCSB 下載 |
| `--jobs` | 1 | 平行處理的結構數 |

## 輸出
- `<out>.svg`：圖（文字保留為可編輯文字）
- `<out 檔名>_data.xlsx`：
  - `clusters`：每個 cluster 的 n_obs、n_SS、三個區域的距離中位數、氫鍵比例與顏色等級
  - `observations`：每一列觀測的算出值，**失敗的列會寫出原因**（`status` 欄）
  - `not_drawn`：沒畫到的 cluster 與原因（見下）

## 工具在做什麼（每個結構）
1. 把結構的蛋白質 Cα 疊合到參考激酶 1O6K（`reference.json`，內含 8 個 anchor 座標：ATP1–5、HAP1–3）
2. 把 `ligand_smiles` 對到晶體裡的配體（只看元素與連接關係，PDB 的鍵級不採用）
3. 找 SS 在配體上的位置（最多 20 個 match），量到各 anchor 的最近距離
4. 查 PDBe 預算好的 Arpeggio 交互作用（水、金屬、其他配體不算）。氫鍵判定：
   - ATP1-2：SS 到 ATP1/ATP2 ≤ gate，**且**和 hinge 殘基（1O6K 的 E230/Y231/A232 對應位置）有氫鍵
   - ATP4-5、HAP1-3：SS 到該區域 ≤ gate，**且**和任一胺基酸殘基有氫鍵
5. 每個 cluster：距離取中位數；氫鍵比例 = 有氫鍵的觀測 ÷ 所有有效觀測

## 限制（請讀）
- **沒有任何有效觀測的 cluster 畫不出來**（沒有距離就沒有位置）。工具不會偷偷省略：
  終端機會警告、`not_drawn` 分頁列出原因（結構檔找不到、配體圖與 SMILES 對不上、SS 在配體上找不到等）。
  要讓某個 cluster 出現在圖上，SS 表裡必須有至少一列能成功算出的觀測。
- 氫鍵來自 PDBe；PDBe 沒有該結構的預算紀錄時，該列 `status = no PDBe record`，**氫鍵一律當作沒有**（距離仍照算），
  請留意 `observations` 分頁。
- PDBe 查詢與 `--download` 需要連網；其餘計算離線即可。
- 參考結構與 anchor 固定為 1O6K（`reference.json`），不能在命令列改。
- 本工具包只畫圖，不包含 SS 的產生、分群、統計檢定。

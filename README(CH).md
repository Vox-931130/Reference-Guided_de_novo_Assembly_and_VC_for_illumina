# 🧬 病毒 Illumina 參考引導式疊代組裝與變異分析管線 (Viral Illumina Reference-Guided Iterative Assembly Pipeline)

本專案是一套專為 **Illumina 短讀長定序資料（支援雙端 PE 與單端 SE）**設計的自動化病毒基因體組裝與變異位點分析管線（Pipeline）。透過整合環境稽核、品質過濾、雙端序列同步修復、多參考基因庫合併索引、動態最佳參考株挑選與多輪疊代共識序列組裝（Iterative Consensus Assembly），協助研究人員從原始 FASTQ 檔案一鍵產出高精準度的病毒共識基因體（Consensus FASTA）與 VCF 變異位點檔案。

## 📋 目錄

* [分析流程架構](#-分析流程架構)
* [專案目錄結構](#-專案目錄結構)
* [環境需求與前置準備](#-環境需求與前置準備)
* [參數設定說明 (`config.sh`)](#-參數設定說明-configsh)
* [快速開始與執行方式](#-快速開始與執行方式)
* [輸出結果說明](#-輸出結果說明)
* [模組腳本總覽](#-模組腳本總覽)

## 🔄 分析流程架構

執行主控腳本 `main.sh` 時，管線會依序串接 `07_Code/` 中的各個核心模組，完成以下六大階段的自動化分析：

```mermaid
graph TD
    A[01_Data_FASTQ 原始序列 & 04-2_Reference_Data 參考基因組] --> B(Stage 1: env_check.sh 環境與依賴套件檢查)
    B --> C(Stage 2: fastp_filtering.sh 品質過濾與 FastQC 評估)
    C --> D(Stage 2.5: repair_batch.sh 雙端序列同步修復)
    D --> E(Stage 3: ref_prepare.sh 參考基因庫合併與索引建立)
    E --> F(Stage 4: iterative_assembly.sh 動態挑選最佳參考株與多輪疊代組裝)
    F --> G(Stage 5 & 6: post_processing.sh 後處理 & validation_check.sh 完整性稽核)
    G --> H[產出最終 Consensus FASTA、VCF 變異檔與全流程稽核報告]
```

1. **Stage 1 — 環境與前置依賴檢查 (`env_check.sh`)**：驗證專案目錄結構與寫入權限、檢查必要生資軟體、確認磁碟剩餘空間（建議 $\ge 5\text{ GB}$），並自動記錄系統硬體、Git 狀態與工具版本資訊。
2. **Stage 2 — 品質過濾與切除 (`fastp_filtering.sh`)**：自動辨識雙端（PE）與單端（SE）樣本，使用 `fastp` 進行低品質鹼基修剪（預設 $Q \ge 20$、長度 $\ge 50\text{ bp}$），並針對清洗後的序列執行 `FastQC` 評估。
3. **Stage 2.5 — 雙端定序檔案同步修復 (`repair_batch.sh`)**：呼叫 BBMap 的 `repair.sh` 檢查並修復雙端 FASTQ 檔案的配對同步性，將孤立序列（Singletons）獨立輸出，避免後續比對發生錯位。
4. **Stage 3 — 參考基因庫準備與索引建立 (`ref_prepare.sh`)**：將 `04-2_Reference_Data(FASTA)/` 中的單一或多個參考基因體合併為統一的 `reference.fasta`，並建立 `BWA` 與 `Samtools faidx` 索引。
5. **Stage 4 — 疊代組裝與變異位點分析 (`iterative_assembly.sh`)**：
   * 先將樣本比對至合併參考基因庫，依據比對到的 Reads 數量自動挑選最適合的參考序列（`best_contig`）。
   * 執行最多 3 輪（`MAX_ITERATIONS=3`）的「比對 $\rightarrow$ `bcftools` 變異偵測 $\rightarrow$ 更新共識序列」疊代迴圈，並透過比對前後輪 VCF 的 MD5 雜湊值偵測是否收斂（Convergence），提早結束多餘疊代。
6. **Stage 5 & 6 — 後處理標準化與全流程稽核 (`post_processing.sh` & `validation_check.sh`)**：提供序列標頭正規化、深度覆蓋率計算、VCF 品質過濾，並對全管線的輸入、比對深度與產出共識序列進行最終完整性稽核。

## 📁 專案目錄結構

執行 `main.sh` 後，系統會自動初始化並維護以下標準化資料夾架構（所有核心程式碼皆統一放置於 `07_Code/` 目錄下）：

```text
Project_Root/
├── 01_Data_FASTQ/                        # [輸入] 放置原始 Illumina 定序檔 (.fastq / .fq / .gz)
├── 02_FastQC/
│   └── 02-1_clean/                       # [輸出] 清洗後序列的 FastQC 品質評估報告
├── 03_Clean_FASTQ/                       # [輸出] 經 fastp 過濾與 repair 同步修復後的乾淨序列
├── 04_Reference/
│   ├── 04-1_Merged_Reference(FASTA)/     # [中間產物] 合併後的統一參考基因庫 (reference.fasta) 與索引
│   ├── 04-2_Reference_Data(FASTA)/       # [輸入] 放置一或多個候選病毒參考基因體 (.fasta / .fa / .fna)
│   └── 04-3_Temp_Selected_Ref/           # [暫存] 各樣本在多輪疊代過程中動態更新的參考序列
├── 05_Assembly(FASTA_and_FASTQ)/
│   ├── 05-1_Merged_FASTA_files/          # [輸出] 最終完成疊代組裝的各樣本共識基因體 (*_consensus.fasta)
│   ├── 05-2_Intermediate_product/        # [中間產物] 各樣本每輪疊代的 BAM、VCF 與中繼共識序列
│   └── 05-3_VC/                          # [輸出] 各樣本最終收斂的變異位點檔 (*.vcf.gz 與 .csi 索引)
├── 06_Report/
│   ├── 06-1_All_sample_location/         # [紀錄] 原始、清洗後與參考基因組的絕對路徑稽核清單
│   ├── 06-2_Version_History/             # [紀錄] 執行當下的工具版本、Git Commit 與硬體規格紀錄
│   └── 06-3_Logs/                        # [紀錄] 主控腳本、各模組執行日誌、fastp 報表與最終稽核報告
├── 07_Code/                              # [程式] 核心自動化管線腳本
│   ├── main.sh                           #        主控執行腳本（管線唯一入口）
│   ├── config.sh                         #        全域路徑與執行緒設定檔
│   ├── env_check.sh                      #        環境預檢、權限驗證與版本稽核模組
│   ├── fastp_filtering.sh                #        fastp 品質過濾與 FastQC 評估模組
│   ├── repair_batch.sh                   #        BBMap repair.sh 雙端序列同步修復模組
│   ├── ref_prepare.sh                    #        參考基因體合併與 BWA/Samtools 索引模組
│   ├── iterative_assembly.sh             #        動態參考株挑選與多輪疊代共識序列組裝模組
│   ├── post_processing.sh                #        共識序列正規化、深度統計與 VCF 過濾模組
│   └── validation_check.sh               #        全流程計算完整性與數據有效性稽核模組
└── sample_reference_mapping.tsv          # [輸出] 各樣本與其自動匹配之最佳參考 Contig 對應總表
```

## 🛠 環境需求與前置準備

請確保系統已安裝以下生物資訊命令列工具（建議透過 Conda / Mamba 建置獨立環境）並加入系統 `PATH` 中：

* **核心分析工具**：
  * `fastp`：高速 FASTQ 品質過濾與接頭修剪工具。
  * `fastqc`：定序資料品質視覺化評估工具。
  * `bwa`：短讀長序列比對工具（BWA-MEM）。
  * `samtools`：SAM/BAM 檔案處理、排序、索引與深度統計工具。
  * `bcftools`：變異位點偵測（Variant Calling）與共識序列（Consensus）生成工具。
  * `bbmap`（需包含 `repair.sh`）：雙端定序檔案同步修復工具（選用，若未安裝則主程式會自動略過該步驟）。

## ⚙️ 參數設定說明 (`config.sh`)

在執行管線前，您可依據運算主機規格檢視並調整 `07_Code/config.sh` 中的全域變數：

| 參數名稱 | 預設值 | 說明 |
| :--- | :--- | :--- |
| `THREADS` | `8` | 分配給比對與資料處理的 CPU 執行緒數量。 |
| `REF_DIR` | `${PROJECT_DIR}/04_Reference/04-1_Merged_Reference(FASTA)` | 合併後參考基因庫的存放目錄。 |
| `REF_GENOME` | `${REF_DIR}/reference.fasta` | 合併後的統一參考基因體檔案路徑。 |
| `TEMP_REF_DIR` | `${PROJECT_DIR}/04_Reference/04-3_Temp_Selected_Ref` | 各樣本疊代過程中的暫存參考序列目錄。 |
| `OUTPUT_DIR` | `${PROJECT_DIR}/05_Assembly(FASTA_and_FASTQ)/05-2_Intermediate_product` | 各樣本組裝中間產物存放目錄。 |

> **💡 進階參數微調**：若需調整疊代次數上限，可編輯 `07_Code/iterative_assembly.sh` 中的 `MAX_ITERATIONS`（預設為 `3`）；若需調整品質過濾門檻，可編輯 `07_Code/fastp_filtering.sh` 中的 `--qualified_quality_phred`（預設 `20`）與 `--length_required`（預設 `50`）。

## 🚀 快速開始與執行方式

### 步驟 1：放入原始定序資料與參考基因組

1. 將待分析的 Illumina FASTQ 檔案（支援 `.fastq`、`.fq`、`.fastq.gz`、`.fq.gz`，雙端檔案請包含 `_R1` / `_R2` 命名標識）放入 `01_Data_FASTQ/`。
2. 將一或多個候選病毒參考基因體（`.fasta`、`.fa` 或 `.fna`）放入 `04_Reference/04-2_Reference_Data(FASTA)/`。

### 步驟 2：啟動自動化分析主程式 (`main.sh`)

請於專案根目錄下直接執行主控腳本 `main.sh`：

```bash
bash 07_Code/main.sh
```

執行期間，所有終端機輸出與錯誤訊息都會同步記錄至 `06_Report/06-3_Logs/pipeline_main.log` 方便即時追蹤與除錯。

## 📊 輸出結果說明

管線執行完畢後，可至以下位置取得最終研究成果與稽核紀錄：

1. **最終共識基因體 (`05_Assembly(FASTA_and_FASTQ)/05-1_Merged_FASTA_files/<樣本名稱>_consensus.fasta`)**：
   * 經過多輪疊代修正後收斂的高準確度病毒全基因體序列。
2. **最終變異位點檔案 (`05_Assembly(FASTA_and_FASTQ)/05-3_VC/<樣本名稱>.vcf.gz`)**：
   * 相對於該樣本最佳參考株的最終變異位點清單（含 `.csi` 索引檔與完整 `##contig` 標頭資訊）。
3. **樣本與參考株對應總表 (`sample_reference_mapping.tsv`)**：
   * 位於專案根目錄，記錄每個樣本在初始比對階段自動匹配到的最佳參考基因體名稱（`Best_Contig`）。
4. **全流程稽核與版本紀錄 (`06_Report/`)**：
   * `06-2_Version_History/version_*.txt`：記錄執行當下的工具版本、CPU 核心數與 Git Commit 資訊。
   * `06-3_Logs/validation_audit_*.txt`：記錄最終 BAM 比對率（Flagstat）、平均覆蓋深度（Average Coverage Depth）與共識序列長度驗證結果。

## 🧩 模組腳本總覽

| 腳本名稱 | 所屬階段 | 功能定位 | 單獨呼叫語法範例 |
| :--- | :--- | :--- | :--- |
| `main.sh` | 主控入口 | 串接全流程六大階段並統一記錄主執行日誌 | `bash 07_Code/main.sh` |
| `config.sh` | 全域設定 | 集中管理專案根目錄、執行緒數與參考/輸出路徑變數 | 由其他腳本透過 `source` 載入 |
| `env_check.sh` | Stage 1 | 檢查目錄權限、軟體依賴、磁碟空間並記錄版本歷史 | `bash 07_Code/env_check.sh` |
| `fastp_filtering.sh` | Stage 2 | 自動區分 PE/SE 樣本執行 `fastp` 過濾與 `FastQC` 評估 | `bash 07_Code/fastp_filtering.sh` |
| `repair_batch.sh` | Stage 2.5 | 呼叫 BBMap `repair.sh` 批次修復雙端序列配對同步性 | `bash 07_Code/repair_batch.sh` |
| `ref_prepare.sh` | Stage 3 | 合併候選參考基因體並建立 `BWA` 與 `Samtools` 索引 | `bash 07_Code/ref_prepare.sh` |
| `iterative_assembly.sh` | Stage 4 | 自動挑選最佳參考株並執行多輪疊代組裝與變異偵測 | `bash 07_Code/iterative_assembly.sh` |
| `post_processing.sh` | Stage 5 | 單一樣本序列正規化、深度統計與 VCF 品質過濾工具 | `bash 07_Code/post_processing.sh -i <fa> -b <bam> -v <vcf> -o <out>` |
| `validation_check.sh` | Stage 6 | 執行參考序列組成、比對深度與共識序列完整性最終稽核 | `bash 07_Code/validation_check.sh` |

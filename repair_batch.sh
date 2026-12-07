#!/bin/bash

# ==========================================
# 批次自動修復雙端定序檔案同步腳本
# ==========================================

# 設定乾淨資料夾路徑（請依您的專案結構調整）
CLEAN_DIR="03_Clean_FASTQ"

echo "=== 開始掃描並修復 ${CLEAN_DIR} 中的雙端 FASTQ 檔案 ==="
echo "--------------------------------------------------"

# 尋找所有結尾為 _R1_..._trimmed.fq.gz 的檔案作為迴圈依據
for r1_path in "${CLEAN_DIR}"/*_R1_*_trimmed.fq.gz; do
    # 若沒有符合的檔案則跳過
    [ -e "$r1_path" ] || continue

    # 自動推導對應的 R2 檔案路徑
    r2_path="${r1_path/_R1_/_R2_}"
    
    # 擷取純檔名與樣本名稱
    filename=$(basename "$r1_path")
    # 這裡假設您的檔名格式為：[樣本名]_R1_[其他後綴]_trimmed.fq.gz
    # 您可以依實際情況微調下面擷取樣本名的邏輯
    sample_name=$(echo "$filename" | sed 's/_R1_.*_trimmed.fq.gz//')

    echo "正在處理樣本: ${sample_name}"

    # 檢查對應的 R2 是否存在
    if [ -f "$r2_path" ]; then
        # 設定修復後的暫存輸出檔名
        r1_rep="${CLEAN_DIR}/${sample_name}_R1_temp_repaired.fq.gz"
        r2_rep="${CLEAN_DIR}/${sample_name}_R2_temp_repaired.fq.gz"
        singletons="${CLEAN_DIR}/${sample_name}_singletons.fq.gz"

        # 執行 BBMap 的 repair.sh
        repair.sh in1="$r1_path" in2="$r2_path" \
                  out1="$r1_rep" out2="$r2_rep" \
                  outs="$singletons" ow=t 2>&1

        # 檢查修復是否成功，成功後直接覆蓋原檔案（或您可以改為保留備份）
        if [ $? -eq 0 ]; then
            mv "$r1_rep" "$r1_path"
            mv "$r2_rep" "$r2_path"
            echo "[成功] 樣本 ${sample_name} 修復完成並已更新！"
        else
            echo "[錯誤] 樣本 ${sample_name} 在 repair 執行時發生異常。"
        fi
    else
        echo "[警告] 找不到與 $r1_path 對應的 R2 檔案 ($r2_path)，跳過此樣本。"
    fi
    echo "--------------------------------------------------"
done

echo "=== 所有檔案批次檢測與修復流程結束 ==="
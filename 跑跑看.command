#!/bin/bash
# ============================================================
#  跑跑看：只用 12 毫秒的衛星訊號算出位置（快照 GPS）
#
#  這個檔案在 Finder 裡雙擊就會打開「終端機」來執行。它會：
#    1. 檢查需要的工具（cargo/rustc、python3、curl、make）有沒有裝。
#    2. 第一次執行時下載公開的 GPS 原始訊號錄音（約 1.1 GB，
#       西班牙 CTTC 研究中心樓頂錄的 100 秒）和當天的衛星軌道檔，
#       並核對 SHA-256，確定檔案沒有壞掉。之後就不用再下載。
#    3. 先用「完整接收機」把 100 秒全部聽完，得到參考答案。
#    4. 從錄音切一個 12 毫秒的「快照」，只留正負號（1 位元），
#       算出位置，看跟參考答案差幾公尺。
#    5. 跑完整個實驗：197 個快照 × 31 種設定（約半分鐘）。
#    6. 如果有裝 Verilator 和支援 RISC-V 的 LLVM，再把快照放進
#       「模擬的晶片」（我的 RISC-V 處理器 + 加速器）裡算一次。
#    7. 產生結果網頁並打開。
#
#  只會「接收、讀檔」，不會發射任何無線電訊號。
# ============================================================

# 先切換到這個檔案所在的資料夾。資料夾名稱有空白和中文，
# 所以 "$(dirname "$0")" 一定要用雙引號包起來。
cd "$(dirname "$0")" || exit 1

fail() {
  echo ""
  echo "$1"
  read -r -p "按 Enter 關閉視窗..."
  exit 1
}

# 1. 檢查工具。Rust 可能裝在 Homebrew 的 rustup 裡，先把常見位置加進 PATH。
export PATH="$HOME/.cargo/bin:/opt/homebrew/opt/rustup/bin:$PATH"
for tool in cargo python3 curl make; do
  if ! command -v "$tool" >/dev/null 2>&1; then
    case "$tool" in
      cargo)   fail "找不到 cargo（Rust 編譯工具）。請到 https://rustup.rs 依照說明安裝，裝好後重新雙擊這個檔案。" ;;
      python3) fail "找不到 python3。請到 https://www.python.org 下載安裝 Python 3。" ;;
      *)       fail "找不到 $tool。請在終端機執行：xcode-select --install（安裝 Xcode 命令列工具）" ;;
    esac
  fi
done
echo "工具都在：$(cargo --version)"

# 2. 下載資料（已經下載過就只核對檢查碼）
echo ""
echo "== 準備資料（第一次要下載約 1.1 GB，請耐心等）=="
make data || fail "下載失敗（需要網路）。上面的訊息會說明原因。"

# 3. 完整接收機：聽完 100 秒，當作參考答案
echo ""
echo "== 先用完整接收機聽完 100 秒（參考答案）=="
make real || fail "完整接收機執行失敗，上面的訊息會說明原因。"

# 4. 一個快照
echo ""
echo "== 只用 12 毫秒、1 位元的快照定位（先驗位置故意給巴塞隆納市中心，離天線約 20 公里）=="
make snap || fail "快照定位失敗。"

# 5. 整個實驗
echo ""
echo "== 跑完整個實驗：197 個快照 × 31 種設定 =="
make sweep || fail "實驗失敗。"

# 6. 晶片模擬（需要 Verilator 和 LLVM；沒有就跳過）
HAVE_HW=1
command -v verilator >/dev/null 2>&1 || HAVE_HW=0
[ -x /opt/homebrew/opt/llvm/bin/clang ] || command -v clang-23 >/dev/null 2>&1 || HAVE_HW=0
if [ "$HAVE_HW" = 1 ]; then
  echo ""
  echo "== 把 5 個真實快照放進模擬晶片（每個約 15 秒，總共約 1.5 分鐘）=="
  make soc-real fw-bench || fail "晶片模擬失敗。"
  if command -v yosys >/dev/null 2>&1; then
    echo ""
    echo "== 算出晶片要用掉多少 FPGA 資源（Yosys，約 30 秒）=="
    make synth > /dev/null || fail "合成失敗。"
  fi
else
  echo ""
  echo "（沒有找到 Verilator 或支援 RISC-V 的 LLVM，跳過晶片模擬。）"
fi

echo ""
echo "== 產生結果網頁 =="
make page || fail "產生網頁失敗。"

echo ""
echo "================ 重點結果 ================"
python3 - <<'PY'
import json, glob
s = json.load(open("out/snap/summary.json"))
c = {x["name"]: x for x in s["cases"]}
for name, label in (("len12_1bit", "12 毫秒、1 位元"), ("len1_1bit", "1 毫秒、1 位元"), ("len12_i16", "12 毫秒、16 位元")):
    x = c[name]
    print(f"{label}：{x['runs']:.0f} 個快照中 {x['success']:.0f} 個誤差在 200 公尺內，"
          f"誤差中位數 {x['median_h_m']:.1f} 公尺，95% 在 {x['p95_h_m']:.1f} 公尺內")
for f in sorted(glob.glob("out/soc/real_*.json")):
    d = json.load(open(f))
    print(f"晶片（{f.split('_')[-1][:-5]} 秒處的快照）：加速器 {d['jobs_bit_exact']:.0f}/{d['jobs']:.0f} 個工作和軟體逐位元相同，"
          f"誤差 {d['err_h_m']:.1f} 公尺，{d['cycles']['total']/1e6:.1f} 百萬個時脈週期")
PY
echo "（參考答案本身也有幾公尺的不確定，說明在 docs/report.md）"
echo ""
echo "完成！現在幫你打開結果網頁 docs/results.html"
open docs/results.html
read -r -p "按 Enter 關閉視窗..."

#!/bin/bash
# ============================================================
#  跑跑看：用自己寫的 GPS 接收器，從「原始無線電訊號檔」算出位置
#
#  這個檔案在 Finder 裡雙擊就會打開「終端機」來執行。它會：
#    1. 檢查需要的工具（cargo/rustc、python3、curl、make）有沒有裝。
#    2. 第一次執行時下載公開的 GPS 原始訊號錄音（約 1.1 GB，
#       西班牙 CTTC 研究中心樓頂錄的 100 秒），並核對 SHA-256，
#       確定檔案沒有壞掉。之後就不用再下載。
#    3. 編譯接收器（Rust），把 100 秒的訊號跑一遍：
#       找衛星 → 追蹤 → 解出導航電文 → 算出位置。
#    4. 印出算出來的經緯度、跟參考點差幾公尺，然後打開結果網頁。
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

# 3. 編譯並執行接收器
echo ""
echo "== 編譯接收器並處理 100 秒的真實訊號 =="
make real || fail "接收器執行失敗，上面的訊息會說明原因。"

# 4. 合成訊號（已知正確答案）也跑一次，然後做結果網頁
echo ""
echo "== 再用「已知答案」的合成訊號驗證一次 =="
make synth || fail "合成訊號測試失敗。"
echo ""
echo "== 產生結果網頁（第一次會建立 Python 虛擬環境，安裝 numpy 和 matplotlib）=="
make page || fail "產生網頁失敗（第一次需要網路安裝套件）。"

echo ""
echo "================ 重點結果 ================"
python3 - <<'PY'
import json
for name, path in (("真實訊號（CTTC 樓頂）", "out/real/summary.json"), ("合成訊號（答案已知）", "out/synth/summary.json")):
    try:
        s = json.load(open(path))
    except OSError:
        continue
    p = s.get("position", {})
    e = s.get("error_vs_truth", {})
    print(f"{name}：")
    print(f"  算出的位置  北緯 {p.get('mean_lat_deg', 0):.6f} 度，東經 {p.get('mean_lon_deg', 0):.6f} 度，高度 {p.get('mean_h_m', 0):.1f} 公尺")
    print(f"  用了幾顆衛星的電文：{sum(1 for c in s['channels'] if c.get('ephemeris_from_signal'))} 顆，位置點數 {int(s['fixes'])}")
    if e:
        print(f"  跟參考點的水平距離：{e.get('error_of_mean_position_h_m', 0):.1f} 公尺")
    print(f"  處理速度：真實時間的 {s.get('realtime_factor', 0):.0f} 倍")
PY
echo "（真實訊號的參考點本身是別的軟體算的，也有約 10-15 公尺的不確定，說明在 docs/report.md）"
echo ""
echo "完成！現在幫你打開結果網頁 docs/results.html"
open docs/results.html
read -r -p "按 Enter 關閉視窗..."

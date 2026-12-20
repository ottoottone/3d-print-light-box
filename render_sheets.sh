#!/bin/bash
# render_sheets.sh [model ...]  -> renders/<model>.png (16:9 sheet) via headless chromium + Mesa
cd "$(dirname "$0")"
mkdir -p renders
PORT=8811
python3 -m http.server $PORT --bind 127.0.0.1 >/dev/null 2>&1 &
SRV=$!
trap "kill $SRV 2>/dev/null" EXIT
sleep 1
MODELS=${@:-$(python3 -c "import json;print(' '.join(json.load(open('models/manifest.json'))))")}
for m in $MODELS; do
  LIBGL_ALWAYS_SOFTWARE=1 GALLIUM_DRIVER=llvmpipe xvfb-run -a -s "-screen 0 1600x900x24" \
    chromium --headless=new --no-sandbox --use-gl=angle --use-angle=gl --ignore-gpu-blocklist \
    --window-size=1600,900 --virtual-time-budget=15000 \
    --screenshot=renders/$m.png "http://127.0.0.1:$PORT/viewer.html?sheet=$m" 2>&1 | grep -E "bytes written"
done

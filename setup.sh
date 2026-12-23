#!/bin/bash
# Run once in a new chat, from inside the cloned repository.
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"; mkdir -p /home/claude
for d in s3d heart tts series real; do
  if [ -e /home/claude/$d ] && [ ! -L /home/claude/$d ]; then echo "/home/claude/$d already exists; not touched"; else ln -sfn "$HERE/$d" /home/claude/$d; fi
done
pip install --break-system-packages -q "bpy==5.3.1" scipy numpy opencv-python-headless pycairo scikit-image scikit-learn piper-tts pillow || pip install --break-system-packages -q bpy scipy numpy opencv-python-headless pycairo scikit-image scikit-learn piper-tts pillow
which ffmpeg >/dev/null || (apt-get update -qq && apt-get install -y -qq ffmpeg)
fc-list | grep -qi "Inter" || (apt-get install -y -qq fonts-inter || true)
V=https://huggingface.co/rhasspy/piper-voices/resolve/main/en/en_US
get(){ [ -s "$HERE/tts/$2" ] || { curl -sfL -m 300 -o "$HERE/tts/$2.part" "$V/$1" && mv "$HERE/tts/$2.part" "$HERE/tts/$2"; } || echo "VOICE NOT DOWNLOADED: $2 (the main agent can add the voice instead)"; }
mkdir -p "$HERE/tts/male"
get lessac/medium/en_US-lessac-medium.onnx v.onnx; get lessac/medium/en_US-lessac-medium.onnx.json v.onnx.json
get ryan/medium/en_US-ryan-medium.onnx male/ryan_med.onnx; get ryan/medium/en_US-ryan-medium.onnx.json male/ryan_med.onnx.json
cd "$HERE/real/sim" && gcc -O3 -march=native -ffast-math rbc.c -o rbc -lm || true
echo "SETUP OK: $(nproc) processors, $(df -h "$HERE" | tail -1 | awk '{print $4}') free"

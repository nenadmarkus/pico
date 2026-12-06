# Python Webcam Demo

Minimal OpenCV webcam demo calling `core/picornt.c` via `ctypes` (pure C core by default, with an optional `--cnn` switch for Stage-2 INT8 Micro-CNN rescoring).

## Requirements
- Python 3, `opencv-python`, `numpy`, and a C11 compiler (`cc`)

## Usage
```bash
# Pure pico core (default, compiles only core/picornt.c)
python3 samples/python/demo.py

# pico + Stage-2 INT8 Micro-CNN (fast | balanced | accurate)
python3 samples/python/demo.py --cnn
python3 samples/python/demo.py --cnn fast
python3 samples/python/demo.py --cnn accurate
```

Press `q` or `Esc` to quit.

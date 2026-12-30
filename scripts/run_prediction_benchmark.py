from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from tyrosar.prediction_benchmark import run_benchmark
run_benchmark(ROOT/'results/pilot_v1',ROOT/'configs/prediction_benchmark_v1.yaml',ROOT/'results/stage2/prediction')

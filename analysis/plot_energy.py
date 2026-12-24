import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "build" / "simulation" / "Release"))

import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import pendulum_sim

def kinetic(theta1, theta2, omega1, omega2)

# setting initial parameters
theta1 = 120
theta2 = 30
times = [0.01, 0.005, 0.0025, 0.00125]

data = []

for dt in times:
    file = str(ROOT / "analysis" / f"pendulum_{dt}.csv")
    pendulum_sim.simulation(theta1, theta2, file, dt, 1000)
    data.append(pd.read_csv(file))



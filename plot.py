"""Directional profile and half-turn average, common linear scale."""

from pathlib import Path
import json
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

f = np.array([x / 2**85 for x in json.loads(Path("profile.json").read_text())])
angles = np.linspace(0, 2 * np.pi, 1441)
j = np.arange(1, len(f) + 1)


def curve(coeff):
    return 1 + 2 * coeff @ np.cos(np.outer(j, angles))


navy, green, red, slate = "#162f4c", "#056457", "#b44217", "#465f71"
fig = plt.figure(figsize=(10, 5.9))


def txt(x, y, s, size=11, c=navy, b=False, align="center"):
    fig.text(
        x,
        y,
        s,
        fontsize=size,
        color=c,
        fontweight="bold" if b else "normal",
        va="top",
        ha=align,
    )


txt(
    0.05,
    0.95,
    "A preferred direction survives. Its opposite cannot just be added.",
    16,
    navy,
    True,
    "left",
)
txt(
    0.05,
    0.878,
    "Wave action divided by its angular mean   /   Dashed circle: isotropic spectrum",
    11,
    slate,
    False,
    "left",
)
for x, y, c, title, caption in [
    (
        0.255,
        curve(f),
        green,
        "Directional solution",
        "Forward 5.017   /   Backward 0.00934",
    ),
    (
        0.745,
        curve(f * (j % 2 == 0)),
        red,
        "Half-turn average",
        "Second harmonic of the imbalance ≈ −0.00441",
    ),
]:
    ax = fig.add_axes([x - 0.19, 0.268, 0.38, 0.49], projection="polar")
    ax.set_ylim(0, 5.35)
    ax.set_yticks([1, 3, 5], ["1", "3", "5"])
    ax.set_rlabel_position(49)
    ax.set_xticks(np.arange(4) * np.pi / 2, ["0°", "90°", "180°", "270°"])
    ax.tick_params(colors=slate, labelsize=9)
    ax.spines["polar"].set_visible(False)
    ax.grid(alpha=0.28)
    ax.plot(angles, y, c=c, lw=2.4)
    ax.fill(angles, y, color=c, alpha=0.19)
    ax.plot(angles, angles * 0 + 1, "--", c=slate, lw=1)
    txt(x, 0.193, title, 13, c, True)
    txt(x, 0.135, caption, 10)
txt(
    0.05,
    0.06,
    "Curves use the 60-mode center. The proven uniform error for each angular profile is below 0.000000064.",
    9,
    slate,
    False,
    "left",
)
fig.savefig("profiles.png", dpi=195)

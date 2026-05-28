import numpy as np
import tifffile
import matplotlib.pyplot as plt
from matplotlib.widgets import Slider

data = tifffile.imread("detrended.tiff")
if data.ndim == 2:
    frames = data.reshape(-1, 160, 1600)
else:
    frames = data
print(f"Total frames: {frames.shape[0]}, each: {frames.shape[1]}x{frames.shape[2]}")

fig, ax = plt.subplots(figsize=(16, 3))
plt.subplots_adjust(bottom=0.25)

# 第一帧，每帧独立归一化
frame0 = frames[0].astype(np.float64)
im = ax.imshow(frame0, cmap="jet", aspect="auto", vmin=frame0.min(), vmax=frame0.max())
ax.set_title("t=0: detrended surface")
cb = plt.colorbar(im, ax=ax, label="Elevation")

ax_slider = plt.axes([0.15, 0.08, 0.7, 0.04])
slider = Slider(ax_slider, "Time step", 0, frames.shape[0] - 1, valinit=0, valstep=1)

def update(val):
    t = int(slider.val)
    f = frames[t].astype(np.float64)
    im.set_data(f)
    im.set_clim(vmin=f.min(), vmax=f.max())  # 关键：每帧重新设置色彩范围
    ax.set_title(f"t={t}: detrended surface")
    fig.canvas.draw_idle()

slider.on_changed(update)
plt.show()
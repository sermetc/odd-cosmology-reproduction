"""Desktop explorer for the flat-universe trajectories."""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.widgets import Slider

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
from flat_orbit import N0, N1, Orbit, flat_budget, gr_fractions, sheet_edge


class Explorer:
    def __init__(self):
        self.figure, (self.velocity, self.densities) = plt.subplots(
            2, 1, sharex=True, figsize=(9, 7)
        )
        self.figure.canvas.manager.set_window_title("Flat-universe explorer")
        self.figure.subplots_adjust(left=.14, right=.96, top=.90, bottom=.31, hspace=.25)
        self.figure.suptitle("Flat-universe evolution", fontsize=19)
        self.velocity.set_ylabel("Dilaton velocity  x")
        self.densities.set_ylabel("Density parameter  Ω")
        self.densities.set_xlabel("Expansion  N = ln(a)")
        self.velocity.set_xlim(N0, N1)
        for ax in (self.velocity, self.densities):
            ax.grid(alpha=.22)
        self.speed, = self.velocity.plot([], [], color="#175e58", label="Selected trajectory")
        self.velocity.axhline(0, color="#666666", linestyle="--", label="GR reference")
        self.velocity.legend(loc="upper right", fontsize=9)
        self.components = [
            self.densities.plot([], [], color=color, label=name)[0]
            for name, color in (("Radiation", "#0072b2"), ("Dust", "#d55e00"),
                                ("Vacuum", "#00865b"), ("Flux", "#975a9c"))
        ]
        self.reference, = self.densities.plot([], [], "--", color="#555555", label="GR dust")
        self.densities.legend(loc="upper right", ncol=3, fontsize=9)
        self.x = Slider(self.figure.add_axes([.24, .18, .60, .03]), "Initial x",
                        -3, 4, valinit=-1.5, valstep=.05, dragging=False)
        self.h = Slider(self.figure.add_axes([.24, .12, .60, .03]), "Initial flux Ωₕ",
                        0, .9, valinit=0, valstep=.05, dragging=False)
        self.status = self.figure.text(.14, .035, "", fontsize=10)
        self.x.on_changed(self.update)
        self.h.on_changed(self.update)
        self.update()

    def update(self, _value=None):
        x, h = self.x.val, self.h.val
        if flat_budget(x, h) <= 0:
            edge = sheet_edge(h)
            self.clear(f"No positive ordinary density at these settings. Choose x < {edge:.4f} or x > {3-edge:.4f}.")
        else:
            try:
                orbit = Orbit(x, h)
            except (AssertionError, ValueError, FloatingPointError, RuntimeError):
                self.clear("Integration failed at these settings. Choose another initial condition.")
            else:
                self.speed.set_data(orbit.N, orbit.x)
                for line, values in zip(self.components, (orbit.r, orbit.m, orbit.L, orbit.h)):
                    line.set_data(orbit.N, values)
                self.reference.set_data(orbit.N, gr_fractions(orbit.N)[1])
                for axis in (self.velocity, self.densities):
                    axis.relim()
                    axis.autoscale_view(scalex=False)
                self.status.set_text(
                    f"At N = {N1:g}     x = {orbit.x[-1]:.4g}     "
                    f"Δφ = {orbit.delta_phi:.4g}     ΩΛ = {orbit.L[-1]:.4g}"
                )
        self.figure.canvas.draw_idle()

    def clear(self, message):
        for line in (self.speed, *self.components, self.reference):
            line.set_data([], [])
        self.status.set_text(message)


if __name__ == "__main__":
    explorer = Explorer()
    plt.show()

"""Quasi-static R–Z two-group sensitivity using two fresh-core sodium states."""

import json
from pathlib import Path

import numpy as np

from components.ihx.ihx import rho_na
from ports import save
from .hotspots import frame_time


KEYS = (
    "D1",
    "D2",
    "Sa1",
    "Sa2",
    "s12",
    "s21",
    "nus12",
    "nus21",
    "multiplication1",
    "multiplication2",
    "nuSf1",
    "nuSf2",
    "Sf1",
    "Sf2",
    "chi1",
    "chi2",
)


class RZDiffusion:
    """Cell-centred two-group finite volumes on cylindrical annuli."""

    def __init__(self, config):
        baseline = config["baseline"]
        low = config["reduced_sodium"]
        self.low_ratio = low["density_ratio"]
        self.subdivisions = baseline["nr_per_region"]
        self.nz = baseline["nz"]
        boundaries = baseline["radial_boundaries_m"]
        radial = [
            np.linspace(a, b, self.subdivisions + 1)[:-1]
            for a, b in zip(boundaries, boundaries[1:])
        ]
        self.r = np.concatenate([*radial, [boundaries[-1]]])
        self.z = np.linspace(0, baseline["height_m"], self.nz + 1)
        self.volumes = np.pi * np.diff(self.r**2)[:, None] * np.diff(self.z)
        self.n = self.volumes.size
        self.extrapolation = baseline["vacuum_extrapolation_D"]
        self.base = np.array([[r[k] for k in KEYS] for r in baseline["regions"]])
        self.slope = (
            np.array([[r[k] for k in KEYS] for r in low["regions"]]) - self.base
        ) / (self.low_ratio - 1)
        if self.base.shape != (6, len(KEYS)) or not 0 < self.low_ratio < 1:
            raise ValueError(
                "The R–Z sensitivity requires six annuli and two density states."
            )
        self.links, self.faces = self.geometry()
        self.seed = np.ones(2 * self.n)

    def geometry(self):
        links, boundary = [], []
        for i in range(len(self.r) - 1):
            dr = (self.r[i + 1] - self.r[i]) / 2
            area = np.pi * (self.r[i + 1] ** 2 - self.r[i] ** 2)
            for j in range(self.nz):
                dz = self.z[j + 1] - self.z[j]
                p = i * self.nz + j
                radial_area = 2 * np.pi * self.r[i + 1] * dz
                if i < len(self.r) - 2:
                    dr_next = (self.r[i + 2] - self.r[i + 1]) / 2
                    links.append((p, p + self.nz, radial_area, dr, dr_next))
                else:
                    boundary.append((p, radial_area, dr))
                if j < self.nz - 1:
                    dz_next = self.z[j + 2] - self.z[j + 1]
                    links.append((p, p + 1, area, dz / 2, dz_next / 2))
                else:
                    boundary.append((p, area, dz / 2))
                if j == 0:
                    boundary.append((p, area, dz / 2))
        return np.array(links).T, np.array(boundary).T

    def leakage(self, diffusivity):
        p, q, area, dp, dq = self.links
        p, q = p.astype(int), q.astype(int)
        b, face, distance = self.faces
        b = b.astype(int)
        vol = self.volumes.ravel()
        g = area / (dp / diffusivity[p] + dq / diffusivity[q])
        mat = np.zeros((self.n, self.n))
        mat[p, q] = -g / vol[p]
        mat[q, p] = -g / vol[q]
        diagonal = -mat.sum(axis=1)
        np.add.at(
            diagonal,
            b,
            face
            * diffusivity[b]
            / (distance + self.extrapolation * diffusivity[b])
            / vol[b],
        )
        np.fill_diagonal(mat, diagonal)
        return mat

    def solve(self, density):
        if (
            not np.all(np.isfinite(density))
            or density.min() < self.low_ratio - 1e-8
            or density.max() > 1 + 1e-8
        ):
            raise ValueError(
                f"Sodium density outside the two OpenMC states: {density.min():.5f} to {density.max():.5f}"
            )
        data = self.base[:, None, :] + self.slope[:, None, :] * (
            density[:, :, None] - 1
        )
        cells = np.repeat(data, self.subdivisions, axis=0)
        xs = dict(zip(KEYS, cells.reshape(self.n, -1).T, strict=True))
        d = np.diag
        a = np.block(
            [
                [
                    self.leakage(xs["D1"])
                    + d(xs["Sa1"] + xs["s12"] - xs["multiplication1"]),
                    -d(xs["nus21"]),
                ],
                [
                    -d(xs["nus12"]),
                    self.leakage(xs["D2"])
                    + d(xs["Sa2"] + xs["s21"] - xs["multiplication2"]),
                ],
            ]
        )
        f = np.block(
            [
                [d(xs["chi1"] * xs["nuSf1"]), d(xs["chi1"] * xs["nuSf2"])],
                [d(xs["chi2"] * xs["nuSf1"]), d(xs["chi2"] * xs["nuSf2"])],
            ]
        )
        operator = np.linalg.solve(a, f)
        flux = self.seed / np.linalg.norm(self.seed)
        for _ in range(1000):
            new = operator @ flux
            k = np.linalg.norm(new)
            new /= k
            if np.linalg.norm(new - flux) < 1e-11:
                flux = new
                break
            flux = new
        else:
            raise ArithmeticError("R–Z mode did not converge.")
        self.seed = flux
        rhs = (f @ flux) / k
        residual = np.linalg.norm(a @ flux - rhs) / np.linalg.norm(rhs)
        if residual > 1e-9 or flux.min() < -1e-11:
            raise ArithmeticError(f"R–Z balance failed: {residual:.3e}")
        phi1, phi2 = flux.reshape(2, self.n)
        fraction = (xs["Sf1"] * phi1 + xs["Sf2"] * phi2).reshape(
            self.volumes.shape
        ) * self.volumes
        fraction /= fraction.sum()
        # Shape-only flux, volume-average of the sum of the groups is unity.
        phi = flux.reshape(2, *self.volumes.shape)
        phi /= np.sum(phi * self.volumes) / self.volumes.sum()
        return k, residual, phi, fraction


class SodiumShape:
    def __init__(self, config_path):
        config = json.loads(Path(config_path).read_text(encoding="utf-8"))
        self.model = RZDiffusion(config)
        self.reference_density = rho_na(config["reference_temperature_K"])
        self.anchor = None
        self.original_weights = None
        self.history = []
        self.frames = []
        self.current = None

    def state(self, core):
        regions = []
        for assembly in ("Driver", "Reflector", "Blanket"):
            banks = [b for b in core.banks if b.kind == assembly]
            temperatures = np.array([[u[-1] for u in b.state] for b in banks])
            average = np.average(temperatures, axis=0, weights=[b.n for b in banks])
            regions.append([rho_na(t) / self.reference_density for t in average])
        return np.array([regions[0]] * 4 + regions[1:])

    def update(self, core, time):
        if time == 0:
            self.original_weights = np.array(core.weights)
            return
        self.recompute(core)

    def recompute(self, core):
        density = self.state(core)
        k, residual, phi, fraction = self.model.solve(density)
        axis = fraction.sum(axis=0)
        if self.anchor is None:
            self.anchor = axis
        corrected = self.original_weights * axis / self.anchor
        corrected /= corrected.sum()
        core.weights = corrected.tolist()
        self.current = k, residual, phi, fraction * corrected / axis, density

    def sample(self, core, time, power):
        if time == 0:
            self.recompute(core)
        k, residual, phi, fraction, density = self.current
        source = power * fraction / self.model.volumes
        if abs(np.sum(source * self.model.volumes) - power) > max(1e-6, 1e-12 * power):
            raise ArithmeticError(
                "R–Z heat source does not conserve the supplied power."
            )
        index = np.unravel_index(np.argmax(source), source.shape)
        self.history.append(
            dict(
                time_s=time,
                k_shape_model=k,
                eigen_residual=residual,
                density_ratio_min=density.min(),
                density_ratio_max=density.max(),
                max_fixed_shape_change_pct=100
                * np.max(np.abs(np.array(core.weights) / self.original_weights - 1)),
                peak_r_index=int(index[0] + 1),
                peak_z_index=int(index[1] + 1),
                peak_homogenized_q_W_m3=source[index],
            )
        )
        if frame_time(time):
            self.frames.append((time, phi.copy(), source))

    def save(self, directory):
        save(directory / "rz_history.csv", self.history)
        times, flux, heat = zip(*self.frames, strict=True)
        np.savez_compressed(
            directory / "rz_frames.npz",
            time_s=times,
            phi_rel=flux,
            homogenized_q_W_m3=heat,
            r_edges_m=self.model.r,
            z_edges_m=self.model.z,
        )

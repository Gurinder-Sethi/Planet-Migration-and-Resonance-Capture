import sys
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np

def latest_density_file(out_dir: Path) -> Path:
    files = [
        p for p in out_dir.glob("gasdens*.dat")
        if p.stem.removeprefix("gasdens").isdigit()
    ]
    if not files:
        raise FileNotFoundError(f"No numeric gasdensN.dat files found in {out_dir}")
    return max(files, key=lambda p: int(p.stem.removeprefix("gasdens")))

def main():
    out_dir = Path(sys.argv[1]).expanduser() if len(sys.argv) > 1 else Path("~/fargo3d/outputs/fargo").expanduser()
    save_path = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("figures/fargo_density.png")

    nx, ny = 384, 128
    xmin, xmax = -np.pi, np.pi
    ymin, ymax = 0.4, 2.5

    snap = latest_density_file(out_dir)
    sigma = np.fromfile(snap, dtype=np.float64).reshape((ny, nx))

    fig, ax = plt.subplots(figsize=(9, 4.5))
    im = ax.imshow(
        sigma,
        origin="lower",
        aspect="auto",
        extent=[xmin, xmax, ymin, ymax],
        norm=LogNorm(vmin=np.percentile(sigma, 1), vmax=np.percentile(sigma, 99.5)),
        cmap="inferno",
    )
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label(r"Gas surface density $\Sigma$ (code units)")

    ax.set_xlabel(r"Azimuth $\phi$ (rad)")
    ax.set_ylabel(r"Radius $r$ (code units)")
    ax.set_title(f"FARGO3D Gas Surface Density ({snap.name})")

    fig.tight_layout()
    save_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(save_path, dpi=150)
    print(f"Loaded {snap} (shape={sigma.shape}) -> saved {save_path}")


if __name__ == "__main__":
    main()
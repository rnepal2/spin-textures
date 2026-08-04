"""Small CLI for inspecting reference topological charges."""

from __future__ import annotations

import argparse
import json

from .models import TextureParams
from .textures import generate_texture
from .topology import compute_topology


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("kind", help="Texture kind, e.g. skyrmion or antiskyrmion")
    parser.add_argument("--grid", type=int, default=101)
    parser.add_argument("--extent", type=float, default=1.35)
    parser.add_argument("--radius", type=float, default=0.48)
    parser.add_argument("--wall-width", type=float, default=0.16)
    args = parser.parse_args()

    params = TextureParams(radius=args.radius, wall_width=args.wall_width)
    grid = generate_texture(args.kind, params, size=args.grid, extent=args.extent)
    result = compute_topology(grid, extent=args.extent)

    print(
        json.dumps(
            {
                "kind": args.kind,
                "grid": args.grid,
                "extent": args.extent,
                "finite_difference_q": result.finite_difference_q,
                "solid_angle_q": result.solid_angle_q,
                "boundary_coherence": result.boundary_coherence,
                "max_neighbor_angle": result.max_neighbor_angle,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()


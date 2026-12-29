"""Resolve a CUDA aperture approximation before the optical worker starts."""

import argparse
from decimal import Decimal, InvalidOperation
import math

from optics import D6H


def fraction(value):
    f = float(value)
    if not 0 <= f <= 1:
        raise argparse.ArgumentTypeError("expected a fraction between 0 and 1")
    return f


def percent(value):
    # Both spellings must produce the same float in the checkpoint recipe.
    try:
        p = Decimal(value)
        if p.is_finite() and 0 <= p <= 100:
            return float(p / 100)
    except InvalidOperation:
        pass
    raise argparse.ArgumentTypeError("expected a percentage between 0 and 100")


def add_ray_options(p):
    g = p.add_argument_group("CUDA T-matrix field (coherent amplitudes, both polarizations)")
    g.add_argument(
        "--ray-model",
        choices=("auto", "po", "hybrid", "go-packet"),
        default="auto",
        help="auto selects hybrid on tested SciIce columns and full PO elsewhere. "
        "po evaluates every retained polygon. hybrid uses exact PO for the shadow "
        "and strong rays, moment packets for the rest. go-packet uses a circular "
        "ray profile (experimental, including the shadow unless a power is specified). "
        "Automatic CUDA profile for SciIce n=1.3116, D/H=0.7, ka=20..200, "
        "solid (depth 8 or 34) or hollow mu=0.8 (depth 8).",
    )
    choice = g.add_mutually_exclusive_group()
    choice.add_argument(
        "--po-percent",
        type=percent,
        dest="po_percentage",
        metavar="P",
        help="percentage of non-shadow GO power kept in full PO for each incidence, "
        "e.g. 99.9. Implies hybrid with auto. Defaults on the reference columns "
        "are 99.5 at ka=20, 99.8 through 40, then 99.9. This controls power only.",
    )
    choice.add_argument(
        "--po-power",
        type=fraction,
        metavar="F",
        help="same power budget as a fraction in [0,1], e.g. 0.999. "
        "Zero retains the shadow in PO and one requests full PO.",
    )
    g.add_argument(
        "--packet-profile",
        choices=("gaussian", "sinc"),
        help="override the moment profile for weak apertures. Implies hybrid with auto.",
    )


def reference_column(shape, ka, index):
    """The reference H/D uses the diameter through vertices."""
    if (
        shape.kind not in (1, 10)
        or shape.kappa
        or shape.symmetry != D6H
        or index != 1.3116
        or not 20 <= ka <= 200
    ):
        return False
    ratio = shape.particle[2] / shape.particle[1]
    if not math.isclose(ratio, 0.7):
        return False
    if shape.kind == 10:
        mu = ratio * math.tan(math.radians(shape.particle[3]))
        return math.isclose(mu, 0.8, abs_tol=1e-5)
    return True


def calibrated(a, shape):
    return (
        reference_column(shape, a.ka, a.ri[0])
        and (a.depth == 8 or shape.kind == 1 and a.depth == 34)
        and not shape.trace_jones
        and a.beam_importance <= 1e-8
    )


def resolve(a, shape, saved=None):
    """Return only effective worker options. Full PO keeps the original schema."""
    model = a.ray_model
    power = a.po_power if a.po_percentage is None else a.po_percentage
    profile = a.packet_profile
    implicit = model == "auto" and power is None and profile is None
    if implicit and saved is not None:
        # Never change an unfinished run to a different approximation. Older
        # streams with no field-law keys were always built with full PO.
        model = saved.get("ray_model", "po")
        power = saved.get("po_power")
        profile = saved.get("packet_profile")
    supported = (
        getattr(a, "backend", "cuda") == "cuda"
        and getattr(a, "diffraction", "surface") == "surface"
        and getattr(a, "hybrid", None) is None
        and getattr(a, "outgoing_eps", None) is None
    )
    if model == "auto":
        if implicit and not (supported and calibrated(a, shape)):
            return {}
        model = "hybrid"
    if model == "po":
        if power is not None or profile is not None:
            raise ValueError("--ray-model po cannot be combined with a packet or power setting")
        return {}
    if not supported:
        raise ValueError(
            "ray packets require direct CUDA surface T mode without --hybrid or --outgoing-eps"
        )
    if shape.kind not in (1, 10) or shape.kappa or a.ri[0] < 1:
        raise ValueError("ray packets require a real index >= 1 and a type 1 or 10 column")
    if power is not None and not 0 <= power <= 1:
        raise ValueError("PO power fraction must be in [0,1]")
    if model == "go-packet":
        if profile is not None:
            raise ValueError("--packet-profile requires --ray-model hybrid or auto")
        if power is None:
            return {"ray_model": model}
    elif model == "hybrid":
        profile = profile or ("sinc" if shape.kind == 1 else "gaussian")
        if profile not in ("sinc", "gaussian"):
            raise ValueError("unknown aperture profile")
        if power is None:
            # Leave margin at large size. These are GO power budgets,
            # measured at fixed optical settings, not relative error bounds.
            power = 0.999
            if reference_column(shape, a.ka, a.ri[0]):
                if a.ka <= 20:
                    power = 0.995
                elif a.ka <= 40:
                    power = 0.998
    else:
        raise ValueError("unknown ray model")
    if power == 1 and not (implicit and saved is not None):
        return {}
    options = {"ray_model": model, "po_power": power}
    if profile is not None:
        options["packet_profile"] = profile
    return options

from typing import Literal

from AeViz.utils.snewpy.neutrino_detectors import (
    baksan,  # noqa: F401
    borexino,  # noqa: F401
    darkside,  # noqa: F401
    dune,  # noqa: F401
    halo,  # noqa: F401
    halo1kt,  # noqa: F401
    hyperk,  # noqa: F401
    icecube,  # noqa: F401
    juno,  # noqa: F401
    kamland,  # noqa: F401
    km3net,  # noqa: F401
    lvd,  # noqa: F401
    lz,  # noqa: F401
    microboone,  # noqa: F401
    nova,  # noqa: F401
    pandax,  # noqa: F401
    sbnd,  # noqa: F401
    snop,  # noqa: F401
    superk,  # noqa: F401
    xenonnt,  # noqa: F401
)

detectors_list = Literal[
    "superk",
    "hyperk",
    "icecube",
    "km3net",
    "lvd",
    "kamland",
    "borexino",
    "juno",
    "snop",
    "nova",
    "halo",
    "halo1kt",
    "dune",
    "microboone",
    "sbnd",
    "baksan",
    "darkside",
    "xenonnt",
    "lz",
    "pandax",
]

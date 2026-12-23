import sys  # noqa: I001, N999

from AeViz.AeViz import AeViz
from AeViz.plot_utils.mpl_converters import MplaerrayConverter, aerray

from matplotlib import units

units.registry[aerray] = MplaerrayConverter()

ae = AeViz()

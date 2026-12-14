import re

from AeViz.units import u


def merge_strings(*args):
    """
    Marges the strings keeping in mind that they can have latex sintax
    in them
    """
    if len(args) == 0:
        return None
    if len(args) == 1:
        return args
    if any([ar is None for ar in args]):
        return None
    assert all([type(ar) == str for ar in args]), (
        "Can only be concatenating strings"
    )
    out_string = r""
    for ar in args:
        if out_string.endswith("$") and ar.startswith("$"):
            out_string = out_string[:-1] + ar[1:]
        else:
            out_string += ar
    return out_string


def apply_symbol(latex_str: str, symbol: str = r"\tilde"):
    if latex_str is None:
        return None
    # Check if the string starts and ends with $
    in_math_mode = latex_str.startswith("$") and latex_str.endswith("$")

    # Remove surrounding $ if present
    core_str = latex_str[1:-1] if in_math_mode else latex_str

    # Find the first letter or word before an underscore
    match = re.match(r"([^_]+)(.*)", core_str)

    if not match:
        return latex_str  # Return unchanged if no valid match

    first_part, rest = match.groups()

    # Apply the symbol
    modified = f"{symbol}{{{first_part}}}{rest}"

    # Restore math mode if needed
    return f"${modified}$" if in_math_mode else modified


def split_number_and_unit(s):
    match = re.match(
        r"\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)[ ]*([a-zA-Zµ°/%]*)\s*$",
        s,
    )
    if match:
        number = match.group(1)
        unit = match.group(2)
        return float(number) * u.Unit(unit)
    else:
        raise TypeError(f"String {s} not supported")


def units_from_string(string: str) -> u:
    """
    Convert strings into unit

    Parameters
    ----------
    string : str
        string containing the unit as given by str(Unit)

    Returns
    -------
    u
        unit
    """
    unit = u.dimensionless_unscaled
    if len(string) == 0:
        return unit

    units = string.split(" / ")
    if len(units) == 1:
        num_unit = units[0]
        den_unit = ""
    else:
        num_unit = units[0]
        den_unit = units[1]
    if den_unit.startswith("(") and den_unit.endswith(")"):
        den_unit = den_unit[1:-1]
    num_unit = num_unit.split(" ")
    den_unit = den_unit.split(" ")
    num_unit = [nu for nu in num_unit if len(nu) > 0]
    den_unit = [du for du in den_unit if len(du) > 0]
    pattern = re.compile(r"^([A-Za-z]+)(?:\(([^)]+)\)|(\d+(?:\.\d+)?))?$")
    for uu in num_unit:
        m = pattern.fullmatch(uu)
        if m is None:
            continue
        uuu = m.group(1)
        exp = m.group(2) or m.group(3)
        if exp is None:
            exp = 1
        elif "/" in exp:
            a, b = exp.split("/")
            exp = float(a) / float(b)
        else:
            exp = float(exp)
        unit *= getattr(u, uuu) ** exp
    for uu in den_unit:
        m = pattern.fullmatch(uu)
        if m is None:
            continue
        uuu = m.group(1)
        exp = m.group(2) or m.group(3)
        if exp is None:
            exp = 1
        elif "/" in exp:
            a, b = exp.split("/")
            exp = float(a) / float(b)
        else:
            exp = float(exp)
        unit /= getattr(u, uuu) ** exp
    return unit

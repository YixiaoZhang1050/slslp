"""Shared area-share and unit-count-share syntax for the current demos."""
import math
import re


def normalize_shares(line):
    """Return legacy area-share syntax plus optional count-share bounds.

    Proportion is retained as an alias of AreaProportion. Missing shares are
    unconstrained. CountProportion counts selected units, not beds or cells.
    """
    number = r"(?:\d+(?:\.\d*)?|\.\d+)"
    values = {}
    def extract(match):
        key = match.group(1).lower()
        key = 'area' if key in ('proportion', 'areaproportion') else 'count'
        if key in values:
            raise ValueError('Duplicate area/count proportion field')
        low, high = float(match.group(2)), float(match.group(3))
        if not (math.isfinite(low) and math.isfinite(high) and 0 <= low <= high <= 1):
            raise ValueError('Proportions must satisfy 0 <= minimum <= maximum <= 1')
        values[key] = (low, high)
        return ''
    # Only inspect parameters after the type-name separator.
    name, sep, fields = line.partition(':')
    kept = []
    for field in re.split(r",(?![^\[]*\])", fields):
        if re.match(r"\s*(?:Proportion|AreaProportion|CountProportion)\b", field, re.I):
            match = re.fullmatch(r'\s*(Proportion|AreaProportion|CountProportion)\s*:\s*\[\s*('+number+r')\s*,\s*('+number+r')\s*\]\s*', field, re.I)
            if not match:
                raise ValueError('Invalid proportion field; use AreaProportion: [0.3,0.5] or CountProportion: [0.3,0.5]')
            extract(match)
        else:
            kept.append(field.strip())
    fields = ', '.join(kept)
    low, high = values.get('area', (0.0, 1.0))
    fields = re.sub(r'(\bArea\s*\[[^\]]+\])\s*,?\s*',
                    lambda m: m[1]+f', Proportion: [{low},{high}], ', fields, count=1, flags=re.I)
    return name+sep+fields, values.get('count', (0.0, 1.0))


def add_count_share(model, selected, total_selected, bounds, name):
    low, high = bounds
    if not (0 <= low <= high <= 1):
        raise ValueError('Invalid count proportion bounds')
    if low > 0:
        model.addConstr(selected >= low * total_selected, name=f'CountShareMin_{name}')
    if high < 1:
        model.addConstr(selected <= high * total_selected, name=f'CountShareMax_{name}')

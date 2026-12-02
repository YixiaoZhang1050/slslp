import pandas as pd
from .data_models import GeometricSpecification as GeoSpec
from .data_models import GeometricCell as GeoCell
from .data_models import RegionCandidate
from .data_models import RegionType


def export_regioncandidate_list(regions_list: list[list[RegionCandidate]], file_name: str):
  data_for_export = []
  for regions_sub_list in regions_list:
    for single_region in regions_sub_list:
      row = {
        "area": single_region.area,
        "region_type": single_region.region_type.unit_name,
        "cell_list_index": [single_region.cell_list[0].cell_index, single_region.cell_list[-1].cell_index],
        "boundary": single_region.boundary,
        "is_selected": single_region.is_selected,
      }
      data_for_export.append(row)

  df = pd.DataFrame(data_for_export)
  df.to_csv(f"{file_name}.csv", index=False, encoding="utf-8-sig")


def export_geocell_list(cells_list: list[list[GeoCell]], file_name: str):
  data_for_export = []
  for cells_sub_list in cells_list:
    for single_cell in cells_sub_list:
      row = {
        "area": single_cell.area,
        "cell_index": single_cell.cell_index,
        "is_start": single_cell.is_start,
        "is_terminal": single_cell.is_terminal,
        "boundary": single_cell.boundary,
      }
      data_for_export.append(row)

  df = pd.DataFrame(data_for_export)
  df.to_csv(f"{file_name}.csv", index=False, encoding="utf-8-sig")

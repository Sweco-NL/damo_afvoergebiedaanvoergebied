from pathlib import Path
import sys

import geopandas as gpd
import pandas as pd
import numpy as np

from shapely.geometry import LineString, Point
from shapely.ops import split, substring

from shapely import (
    line_interpolate_point,
    line_locate_point,
)

from dotenv import dotenv_values

from .add_existing_duikers import make_codes_unique

def prepare_lines(
    hydroobjecten,
    overige_watergangen,
):
    hydro_lines = hydroobjecten.copy()
    hydro_lines["source"] = "hydroobject"

    other_lines = overige_watergangen.copy()
    other_lines["source"] = "overige_watergang"

    lines = gpd.GeoDataFrame(
        pd.concat(
            [
                hydro_lines,
                other_lines,
            ],
            ignore_index=True,
        ),
        geometry="geometry",
        crs=hydroobjecten.crs,
    )

    lines = lines.loc[
        lines.geometry.notna()
        & ~lines.geometry.is_empty
    ].copy()

    # Split MultiLineStrings into individual LineStrings
    lines = (
        lines
        .explode(
            index_parts=False,
            ignore_index=True,
        )
        .loc[
            lambda gdf: gdf.geometry.geom_type == "LineString"
        ]
        .copy()
    )

    lines["_line_id"] = np.arange(len(lines))

    # Keep the original line geometry for spatial operations
    lines["_line_geometry"] = lines.geometry

    return lines

def prepare_objects(
    object_layers,
    use_objects,
    crs,
):
    selected_objects = []

    for object_type, object_layer in object_layers.items():
        if not use_objects.get(object_type, False):
            continue

        if object_layer is None or object_layer.empty:
            continue

        object_data = object_layer.copy()

        if "CODE" in object_data.columns:
            object_data.rename(
                columns={"CODE": "code"},
                inplace=True,
            )
        
        if "naam" not in object_data.columns:
            object_data["naam"] = None

        selected_objects.append(
            object_data[
                [
                    "code",
                    "naam",
                    "geometry",
                ]
            ]
            .rename(
                columns={
                    "code": "object_code",
                }
            )
            .assign(
                _object_type=object_type,
            )
        )

    if not selected_objects:
        raise ValueError(
            "No object layers were selected."
        )

    objects = gpd.GeoDataFrame(
        pd.concat(
            selected_objects,
            ignore_index=True,
        ),
        geometry="geometry",
        crs=crs,
    )

    objects = objects.loc[
        objects.geometry.notna()
        & ~objects.geometry.is_empty
    ].copy()

    objects["_object_id"] = np.arange(len(objects))

    return objects

def assign_objects_to_lines(
    objects,
    lines,
    max_object_line_distance,
):
    right_columns = [
        "_line_id",
        "code",
        "source",
        "_line_geometry",
    ]

    assignments = gpd.sjoin_nearest(
        objects,
        lines[
            right_columns + ["geometry"]
        ],
        how="left",
        max_distance=max_object_line_distance,
        distance_col="distance_to_line",
    )

    # Keep one line if there is an exact distance tie
    assignments = (
        assignments
        .sort_values(
            [
                "_object_id",
                "distance_to_line",
                "_line_id",
            ],
            kind="stable",
        )
        .drop_duplicates(
            "_object_id"
        )
    )

    assignments["line_found"] = (
        assignments["_line_id"].notna()
    )

    return assignments
def project_objects(
    assignments,
    crs,
):
    matched = assignments.loc[
        assignments["line_found"]
    ].copy()

    if matched.empty:
        return (
            matched,
            gpd.GeoDataFrame(
                {"geometry": []},
                geometry="geometry",
                crs=crs,
            ),
        )

    matched["distance_along_line"] = line_locate_point(
        matched["_line_geometry"].array,
        matched.geometry.array,
    )

    matched["geometry_projected"] = line_interpolate_point(
        matched["_line_geometry"].array,
        matched["distance_along_line"].to_numpy(),
    )

    # Preserve the original object geometry as WKT
    matched["object_geometry_wkt"] = (
        matched.geometry.to_wkt()
    )

    # Keep only the projected geometry as the active geometry
    projected_objects = gpd.GeoDataFrame(
        matched.drop(
            columns=[
                "geometry",
                "_line_geometry",
            ]
        ),
        geometry="geometry_projected",
        crs=crs,
    ).rename_geometry("geometry")

    return matched, projected_objects
def split_line_group(
    group,
    min_segment_length,
):
    line = group["_line_geometry"].iloc[0]
    line_length = line.length

    cuts = np.unique(
        group[
            "distance_along_line"
        ].to_numpy(dtype=float)
    )

    # Ignore projections at the line endpoints
    cuts = cuts[
        (cuts > 0)
        & (cuts < line_length)
    ]

    # Keep only cuts that create valid segments
    cuts = cuts[
        (cuts >= min_segment_length)
        & (
            cuts
            <= line_length - min_segment_length
        )
    ]

    # Retain one cut from every group of nearby projections
    valid_cuts = []

    for cut in cuts:
        if (
            not valid_cuts
            or cut - valid_cuts[-1]
            >= min_segment_length
        ):
            valid_cuts.append(cut)

    line_id = group["_line_id"].iloc[0]

    if not valid_cuts:
        return pd.DataFrame(
            {
                "_line_id": [line_id],
                "geometry": [line],
            }
        )

    boundaries = np.r_[
        0.0,
        valid_cuts,
        line_length,
    ]

    geometries = [
        substring(line, start, end)
        for start, end in zip(
            boundaries[:-1],
            boundaries[1:],
        )
    ]

    return pd.DataFrame(
        {
            "_line_id": line_id,
            "geometry": geometries,
        }
    )
def split_lines_at_objects(
    lines,
    matched,
    min_segment_length,
):
    # If no objects were matched, return the original lines
    if matched.empty:
        split_lines = lines.drop(
            columns="_line_geometry"
        ).copy()

        return split_lines.loc[
            split_lines.geometry.length
            >= min_segment_length
        ].copy()

    split_segments = (
        matched
        .groupby(
            "_line_id",
            group_keys=False,
        )
        .apply(
            lambda group: split_line_group(
                group,
                min_segment_length,
            )
        )
        .reset_index(drop=True)
    )

    split_segments = gpd.GeoDataFrame(
        split_segments,
        geometry="geometry",
        crs=lines.crs,
    )

    split_line_ids = matched["_line_id"].unique()

    unsplit_lines = lines.loc[
        ~lines["_line_id"].isin(
            split_line_ids
        )
    ].drop(
        columns="_line_geometry"
    )

    line_attributes = lines.drop(
        columns=[
            "geometry",
            "_line_geometry",
        ]
    )

    split_segments = split_segments.merge(
        line_attributes,
        on="_line_id",
        how="left",
    )

    split_lines = gpd.GeoDataFrame(
        pd.concat(
            [
                unsplit_lines,
                split_segments[
                    unsplit_lines.columns
                ],
            ],
            ignore_index=True,
        ),
        geometry="geometry",
        crs=lines.crs,
    )

    split_lines = split_lines.loc[
        split_lines.geometry.length
        >= min_segment_length
    ].copy()

    return split_lines


def split_waterlines_at_objects(
    hydroobjecten: gpd.GeoDataFrame,
    overige_watergangen: gpd.GeoDataFrame,
    stuw: gpd.GeoDataFrame,
    sluis: gpd.GeoDataFrame,
    gemaal: gpd.GeoDataFrame,
    vispassage: gpd.GeoDataFrame,
    afsluitmiddel: gpd.GeoDataFrame,
    use_objects: dict[str, bool],
    min_segment_length: float = 1.0,
    max_object_line_distance: float = 7.5,
):
        object_layers = {
            "stuw": stuw,
            "sluis": sluis,
            "gemaal": gemaal,
            "vispassage": vispassage,
            "afsluitmiddel": afsluitmiddel,
        }
        
        # 1. Prepare water lines
        lines = prepare_lines(
            hydroobjecten=hydroobjecten,
            overige_watergangen=overige_watergangen,
        )

        # 2. Prepare selected objects
        objects = prepare_objects(
            object_layers=object_layers,
            use_objects=use_objects,
            crs=hydroobjecten.crs,
        )

        # 3. Assign every object to its nearest water line
        assignments = assign_objects_to_lines(
            objects=objects,
            lines=lines,
            max_object_line_distance=max_object_line_distance,
        )

        # 4. Project matched objects onto their assigned lines
        matched, projected_objects = project_objects(
            assignments=assignments,
            crs=hydroobjecten.crs,
        )

        # 5. Split lines at the projected object locations
        split_lines = split_lines_at_objects(
            lines=lines,
            matched=matched,
            min_segment_length=min_segment_length,
        )

        return (
            split_lines,
            projected_objects,
        )

        
        
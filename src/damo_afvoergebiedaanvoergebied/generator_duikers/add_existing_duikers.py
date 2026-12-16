import logging
import geopandas as gpd
import pandas as pd
import math

from shapely.geometry import LineString, Point
from shapely.ops import split, substring
from ..utils.general_functions import project_points_and_split_lines, get_endpoints_from_lines


def make_codes_unique(gdf: gpd.GeoDataFrame):
    """
    Add a suffix to duplicate code values.
    """
    result = gdf.copy()
    if "code" not in result.columns:
        return result
    result["code"] = result["code"].astype(str)
    duplicate_codes = result["code"].duplicated(keep=False)
    occurrence = result.groupby("code", sort=False).cumcount()
    result.loc[duplicate_codes, "code"] = (
        result.loc[duplicate_codes, "code"]
        + "-"
        + occurrence.loc[
            duplicate_codes
        ].astype(str)
    )
    return result


def find_duiker_connections(
    duiker_lines: gpd.GeoDataFrame,
    hydro_lines: gpd.GeoDataFrame,
    other_lines: gpd.GeoDataFrame,
    max_distance_duiker: float,
):
    """
    Find the nearest target for every duiker endpoint.
    """
    logging.info("     - find nearest target for every duiker endpoint")
    # Create duiker endpoints
    endpoint_records = []

    for duiker_id, line in zip(
        duiker_lines.index,
        duiker_lines.geometry,
    ):
        endpoint_records.extend(
            [
                {
                    "duiker_id": duiker_id,
                    "endpoint_number": 0,
                    "geometry": Point(line.coords[0]),
                },
                {
                    "duiker_id": duiker_id,
                    "endpoint_number": 1,
                    "geometry": Point(line.coords[-1]),
                },
            ]
        )
    duiker_endpoints = gpd.GeoDataFrame(
        endpoint_records,
        geometry="geometry",
        crs=duiker_lines.crs,
    )

    duiker_endpoints["endpoint_id"] = duiker_endpoints.index

    # Create overige-watergang endpoints
    endpoint_records = []

    for line_id, line in zip(
        other_lines.index,
        other_lines.geometry,
    ):
        endpoint_records.extend(
            [
                {
                    "target_line_id": line_id,
                    "target_side": "start",
                    "geometry": Point(line.coords[0]),
                },
                {
                    "target_line_id": line_id,
                    "target_side": "end",
                    "geometry": Point(line.coords[-1]),
                },
            ]
        )

    overig_endpoints = gpd.GeoDataFrame(
        endpoint_records,
        geometry="geometry",
        crs=duiker_lines.crs,
    )

    # First search for overige-watergang endpoints
    matched_endpoints = gpd.sjoin_nearest(
        duiker_endpoints,
        overig_endpoints[
            [
                "target_line_id",
                "target_side",
                "geometry",
            ]
        ],
        how="left",
        max_distance=max_distance_duiker,
        distance_col="distance",
    )

    logging.info("     - find matching endpoints")
    # First keep only the nearest target endpoint per
    # duiker endpoint.
    matched_endpoints = (
        matched_endpoints
        .sort_values(
            [
                "endpoint_id",
                "distance",
                "index_right",
            ],
            na_position="last",
        )
        .drop_duplicates(
            subset="endpoint_id",
            keep="first",
        )
        .copy()
    )

    matched_endpoints["target_layer"] = "overige_watergang"
    matched_endpoints["match_type"] = "endpoint_overige_watergang"

    # A duiker endpoint must not use the same target
    # endpoint as the other endpoint of that duiker.
    #
    # Keep the shortest connection when both endpoints
    # selected the same overige-watergang endpoint.
    matched_endpoints = (
        matched_endpoints
        .sort_values(
            [
                "duiker_id",
                "target_line_id",
                "target_side",
                "distance",
                "endpoint_number",
            ],
            na_position="last",
            kind="stable",
        )
    )

    matched_endpoints = (
        matched_endpoints
        .drop_duplicates(
            subset=[
                "duiker_id",
                "target_line_id",
                "target_side",
            ],
            keep="first",
        )
    )

    matched_ids = set(
        matched_endpoints.loc[
            matched_endpoints["distance"].notna(),
            "endpoint_id",
        ]
    )

    unmatched_endpoints = duiker_endpoints[
        ~duiker_endpoints["endpoint_id"].isin(
            matched_ids
        )
    ].copy()

    # Create combined network
    network_other_lines = other_lines.copy()
    network_other_lines["target_line_id"] = network_other_lines.index
    network_other_lines["target_layer"] = "overige_watergang"

    network_hydro_lines = hydro_lines.copy()
    network_hydro_lines["target_line_id"] = network_hydro_lines.index
    network_hydro_lines["target_layer"] = "hydroobject"

    network_lines = pd.concat([
        network_other_lines,
        network_hydro_lines
    ]).reset_index(drop=True)
    network_lines["network_id"] = network_lines.index
    
    # Search the remaining endpoints on the network
    logging.info("     - search remaining endpoints on the netwerk")
    if not unmatched_endpoints.empty:
        network_match_records = []

        for endpoint in unmatched_endpoints.itertuples(
            index=False
        ):
            endpoint_geometry = endpoint.geometry

            # Find overige-watergang lines already used by
            # the other endpoint of this duiker.
            used_other_line_ids = set(
                matched_endpoints.loc[
                    (
                        matched_endpoints["duiker_id"]
                        == endpoint.duiker_id
                    )
                    & matched_endpoints[
                        "target_layer"
                    ].eq("overige_watergang"),
                    "target_line_id",
                ]
            )

            candidate_network_lines = network_lines[
                ~(
                    network_lines["target_layer"].eq(
                        "overige_watergang"
                    )
                    & network_lines[
                        "target_line_id"
                    ].isin(used_other_line_ids)
                )
            ].copy()

            if candidate_network_lines.empty:
                network_match_records.append(
                    {
                        "endpoint_id": endpoint.endpoint_id,
                        "duiker_id": endpoint.duiker_id,
                        "endpoint_number": (
                            endpoint.endpoint_number
                        ),
                        "target_layer": None,
                        "target_line_id": None,
                        "target_side": None,
                        "distance": None,
                        "geometry": endpoint_geometry,
                        "match_type": (
                            "projectie_op_lijn"
                        ),
                    }
                )
                continue

            endpoint_gdf = gpd.GeoDataFrame(
                [
                    {
                        "endpoint_id": endpoint.endpoint_id,
                        "duiker_id": endpoint.duiker_id,
                        "endpoint_number": (
                            endpoint.endpoint_number
                        ),
                        "geometry": endpoint_geometry,
                    }
                ],
                geometry="geometry",
                crs=duiker_endpoints.crs,
            )
            candidate_match = gpd.sjoin_nearest(
                endpoint_gdf,
                candidate_network_lines[
                    [
                        "network_id",
                        "target_layer",
                        "target_line_id",
                        "geometry",
                    ]
                ],
                how="left",
                max_distance=max_distance_duiker,
                distance_col="distance",
            )
            candidate_match = (
                candidate_match
                .sort_values(
                    [
                        "distance",
                        "index_right",
                    ],
                    na_position="last",
                )
                .drop_duplicates(
                    subset="endpoint_id",
                    keep="first",
                )
            )
            if candidate_match.empty:
                continue
            candidate = candidate_match.iloc[0]
            network_match_records.append(
                {
                    "endpoint_id": candidate[
                        "endpoint_id"
                    ],
                    "duiker_id": candidate[
                        "duiker_id"
                    ],
                    "endpoint_number": candidate[
                        "endpoint_number"
                    ],
                    "target_layer": candidate[
                        "target_layer"
                    ],
                    "target_line_id": candidate[
                        "target_line_id"
                    ],
                    "target_side": None,
                    "distance": candidate[
                        "distance"
                    ],
                    "geometry": candidate[
                        "geometry"
                    ],
                    "match_type": "projectie_op_lijn",
                }
            )
        network_matches = gpd.GeoDataFrame(
            network_match_records,
            geometry="geometry",
            crs=duiker_endpoints.crs,
        )

    else:
        network_matches = gpd.GeoDataFrame(
            columns=[
                "endpoint_id",
                "duiker_id",
                "endpoint_number",
                "target_layer",
                "target_line_id",
                "target_side",
                "distance",
                "geometry",
                "match_type",
            ],
            geometry="geometry",
            crs=duiker_lines.crs,
        )

    matched_endpoints = matched_endpoints[
        [
            "endpoint_id",
            "duiker_id",
            "endpoint_number",
            "target_layer",
            "target_line_id",
            "target_side",
            "distance",
            "geometry",
            "match_type",
        ]
    ]
    network_matches = network_matches[
        [
            "endpoint_id",
            "duiker_id",
            "endpoint_number",
            "target_layer",
            "target_line_id",
            "target_side",
            "distance",
            "geometry",
            "match_type",
        ]
    ]
    all_matches = pd.concat(
        [
            matched_endpoints,
            network_matches,
        ],
        ignore_index=True,
    )
    all_matches["connected"] = all_matches["distance"].notna()
    return all_matches


def keep_shortest_other_line_connection(
    all_matches: gpd.GeoDataFrame,
    duiker_id_column: str = "duiker_id",
    target_id_column: str = "target_line_id",
    distance_column: str = "distance",
):
    """
    If both endpoints of one duiker connect to the same
    overige_watergang, keep only the shortest connection.

    Other connections, such as connections to hydroobjecten,
    remain unchanged.
    """
    logging.info("     - keep shortest other line connection")
    matches = all_matches.copy()
    required_columns = {
        duiker_id_column,
        target_id_column,
        distance_column,
        "target_layer",
        "connected",
    }
    missing_columns = required_columns - set(matches.columns)
    if missing_columns:
        raise ValueError(
            "Missing columns in all_matches: "
            f"{sorted(missing_columns)}"
        )
    other_matches = matches.loc[
        matches["connected"]
        & matches["target_layer"].eq(
            "overige_watergang"
        )
    ].copy()
    if other_matches.empty:
        return matches

    # Preserve the original order as a deterministic
    # tie-breaker when distances are equal.
    other_matches["_original_order"] = range(len(other_matches))
    other_matches = other_matches.sort_values(
        [
            duiker_id_column,
            target_id_column,
            distance_column,
            "_original_order",
        ],
        kind="stable",
    )

    # Keep the shortest connection per duiker and overige_watergang.
    shortest_matches = other_matches.drop_duplicates(
        subset=[
            duiker_id_column,
            target_id_column,
        ],
        keep="first",
    )
    rejected_index = other_matches.index.difference(
        shortest_matches.index
    )

    # Do not remove rows. Mark the longer connection
    # as invalid so the original match structure remains.
    matches.loc[rejected_index, "connected"] = False

    return matches


def calculate_target_geometries(
    all_matches: gpd.GeoDataFrame,
    other_lines: gpd.GeoDataFrame,
    hydro_lines: gpd.GeoDataFrame,
    min_line_length: float = 1.0,
):
    """
    Calculate exact connection points and split points.
    """
    logging.info("     - calculate target geometries")
    
    # A duiker is valid only when both endpoints are connected
    # and at least one endpoint connects to an
    # overige_watergang.
    connected_matches = all_matches[all_matches["connected"]]

    connection_summary = (
        connected_matches
        .groupby("duiker_id")
        .agg(
            connected_endpoint_count=(
                "endpoint_number",
                "nunique",
            ),
            has_other_watergang=(
                "target_layer",
                lambda values: values.eq(
                    "overige_watergang"
                ).any(),
            ),
        )
    )

    valid_duiker_ids = connection_summary.index[
        (
            connection_summary[
                "connected_endpoint_count"
            ].eq(2)
        )
        & (
            connection_summary[
                "has_other_watergang"
            ]
        )
    ]

    # Invalidate all matches belonging to duikers that do
    # not satisfy the connection requirements.
    all_matches.loc[
        ~all_matches["duiker_id"].isin(valid_duiker_ids),
        "connected",
    ] = False

    other_lookup = other_lines.geometry.to_dict()
    hydro_lookup = hydro_lines.geometry.to_dict()

    split_points = {
        "overige_watergang": {},
        "hydroobject": {},
    }

    target_geometries = []

    for match in all_matches.itertuples():
        if not match.connected or pd.isna(match.distance):
            target_geometries.append(None)
            continue

        if match.target_layer == "overige_watergang":
            target_line = other_lookup[match.target_line_id]

        else:
            target_line = hydro_lookup[
                match.target_line_id
            ]

        if match.match_type == "endpoint_overige_watergang":
            if match.target_side == "start":
                target_point = Point(
                    target_line.coords[0]
                )
            else:
                target_point = Point(
                    target_line.coords[-1]
                )

        else:
            projected_distance = target_line.project(
                match.geometry
            )

            # If the projected point is within the minimum
            # line length of either endpoint, snap it to
            # that endpoint instead of creating a very short
            # split part.
            if projected_distance <= min_line_length:
                target_point = Point(
                    target_line.coords[0]
                )

            elif projected_distance >= (
                target_line.length - min_line_length
            ):
                target_point = Point(
                    target_line.coords[-1]
                )

            else:
                target_point = target_line.interpolate(
                    projected_distance
                )
        target_geometries.append(target_point)

        line_points = split_points[
            match.target_layer
        ].setdefault(
            match.target_line_id,
            [],
        )

        if not any(
            existing.distance(target_point)
            < min_line_length
            for existing in line_points
        ):
            line_points.append(target_point)

    all_matches["target_geometry"] = target_geometries

    split_points_gdf = gpd.GeoDataFrame(
        columns=["line_id", "line_type", "geometry"],
        geometry="geometry",
        crs=all_matches.crs
    )
    for line_type in split_points.keys():
        split_points_gdfx = gpd.GeoDataFrame(
            columns=["line_id", "geometry"],
            geometry="geometry",
            crs=all_matches.crs
        )
        split_points_gdfx["line_id"] = split_points[line_type].keys()
        split_points_gdfx["geometry"] = split_points[line_type].values()
        split_points_gdfx = split_points_gdfx.explode().reset_index(drop=True)
        split_points_gdfx["line_id"] = split_points_gdfx["line_id"].astype(int)
        split_points_gdfx["line_type"] = line_type
        split_points_gdf = pd.concat([split_points_gdf, split_points_gdfx])

    return all_matches, split_points_gdf


def create_extended_duikers(
    all_matches: gpd.GeoDataFrame,
    duiker_lines: gpd.GeoDataFrame,
    point_tolerance: float = 1e-9,
):
    """
    Create extended duikers only when both endpoints
    are connected.

    Duikers with zero or one connected endpoint are
    returned separately as duikers_niet_verbonden.
    """
    logging.info("     - create extended duikers")
    extended_records = []
    not_connected_records = []

    for duiker_id, original_line in zip(
        duiker_lines.index,
        duiker_lines.geometry,
    ):
        matches = all_matches[
            all_matches["duiker_id"] == duiker_id
        ]

        # Both endpoints must be connected.
        connected_matches = matches[
            matches["connected"]
        ]

        connected_endpoint_numbers = set(
            connected_matches["endpoint_number"]
        )

        has_both_connected_endpoints = (
            connected_endpoint_numbers == {0, 1}
        )

        has_other_watergang_connection = (
            connected_matches["target_layer"]
            .eq("overige_watergang")
            .any()
        )

        if (
            not has_both_connected_endpoints
            or not has_other_watergang_connection
        ):
            # Add to duikers_niet_verbonden
            attributes = (
                duiker_lines
                .loc[duiker_id]
                .drop(labels="geometry")
                .to_dict()
            )

            attributes["geometry"] = original_line
            attributes["source"] = "duikers_niet_verbonden"
            attributes["source_line_id"] = duiker_id

            not_connected_records.append(attributes)
            continue

        new_coordinates = list(original_line.coords)

        for match in connected_matches.itertuples():
            target_point = match.target_geometry

            if target_point is None:
                continue

            target_coordinate = tuple(
                target_point.coords
            )[0]

            if match.endpoint_number == 0:
                if target_point.distance(
                    Point(original_line.coords[0])
                ) > point_tolerance:
                    new_coordinates.insert(
                        0,
                        target_coordinate,
                    )

            elif match.endpoint_number == 1:
                if target_point.distance(
                    Point(original_line.coords[-1])
                ) > point_tolerance:
                    new_coordinates.append(
                        target_coordinate
                    )

        # Remove consecutive duplicate points
        cleaned_coordinates = [
            new_coordinates[0]
        ]

        for coordinate in new_coordinates[1:]:
            if Point(
                cleaned_coordinates[-1]
            ).distance(Point(coordinate)) > (
                point_tolerance
            ):
                cleaned_coordinates.append(
                    coordinate
                )

        geometry = LineString(cleaned_coordinates)

        attributes = (
            duiker_lines
            .loc[duiker_id]
            .drop(labels="geometry")
            .to_dict()
        )
        attributes["code"] = attributes["code"]
        attributes["geometry"] = geometry
        attributes["source"] = "duiker"
        attributes["source_line_id"] = duiker_id

        extended_records.append(attributes)

    extended_duikers = gpd.GeoDataFrame(
        extended_records,
        geometry="geometry",
        crs=duiker_lines.crs,
    )

    duikers_niet_verbonden = gpd.GeoDataFrame(
        not_connected_records,
        geometry="geometry",
        crs=duiker_lines.crs,
    )

    return (
        extended_duikers,
        duikers_niet_verbonden,
    )


def add_line_endpoints_to_hydro_split_points(
    source_lines: gpd.GeoDataFrame,
    hydro_lines: gpd.GeoDataFrame,
    split_points: gpd.GeoDataFrame,
    max_distance_duiker: float = 3.0,
    point_tolerance: float = 1e-9,
):
    """
    Add endpoints of source_lines as split points on nearby hydroobjecten.
    """
    logging.info("     - add duiker endpoint to hydroobject")
    endpoint_records = []

    for line in source_lines.geometry:
        if line is None or line.is_empty:
            continue

        endpoint_records.extend(
            [
                {
                    "geometry": Point(line.coords[0]),
                },
                {
                    "geometry": Point(line.coords[-1]),
                },
            ]
        )

    source_endpoints = gpd.GeoDataFrame(
        endpoint_records,
        geometry="geometry",
        crs=source_lines.crs,
    )

    if source_endpoints.empty:
        return split_points

    hydro_for_join = hydro_lines[
        ["geometry"]
    ].copy()

    hydro_for_join["hydro_line_id"] = hydro_for_join.index

    matches = gpd.sjoin_nearest(
        source_endpoints,
        hydro_for_join,
        how="left",
        max_distance=max_distance_duiker,
        distance_col="distance",
    )

    for match in matches.itertuples(
        index=False
    ):
        if pd.isna(match.hydro_line_id):
            continue

        hydro_line_id = match.hydro_line_id
        hydro_line = hydro_lines.loc[hydro_line_id, "geometry"]

        new_split_point = hydro_line.interpolate(
            hydro_line.project(match.geometry)
        )
        if len(split_points[
            (split_points["line_type"] == "hydroobject") & 
            split_points["line_id"] == hydro_line_id
        ].distance(new_split_point) < point_tolerance) == 0:
            split_points = pd.concat([
                split_points,
                gpd.GeoDataFrame(
                    [{
                        "line_type": "hydroobject", 
                        "line_id": hydro_line_id, 
                        "geometry": new_split_point
                    }],
                    geometry="geometry",
                    crs=split_points.crs,
                )
            ])
        
    return split_points


def split_output_lines(
    hydro_lines: gpd.GeoDataFrame,
    other_lines: gpd.GeoDataFrame,
    split_points: gpd.GeoDataFrame,
    extended_duiker_lines: gpd.GeoDataFrame,
    max_distance_duiker: float = 3.0,
    min_line_length: float = 1.0,
):
    """
    Split overige watergangen, add extended duikers,
    then split hydroobjecten using the endpoints of
    the final overige_watergang layer.
    """
    logging.info("     - split output lines")
    # Split original overige watergangen
    projected_points_gdf, split_other_lines = project_points_and_split_lines(
        lines_gdf=other_lines,
        points_gdf=split_points[split_points["line_type"]=="overige_watergang"],
        point_line_index_col="line_id",
        tolerance=1e-9,
    )

    # Add connected and extended duikers
    extended_duiker_lines = pd.concat(
        [
            split_other_lines,
            extended_duiker_lines,
        ],
    ).reset_index(drop=True)

    # Create separate split points for hydroobjecten
    hydro_split_points = add_line_endpoints_to_hydro_split_points(
        source_lines=extended_duiker_lines,
        hydro_lines=hydro_lines,
        split_points=split_points[split_points["line_type"]=="hydroobject"],
        max_distance_duiker=max_distance_duiker
    )

    # Split hydroobjecten only at endpoints of
    # the final layer overige_watergang
    projected_points_gdf, split_hydro_lines = project_points_and_split_lines(
        lines_gdf=hydro_lines,
        points_gdf=hydro_split_points,
        point_line_index_col="line_id",
        tolerance=1e-9,
    )
    return split_hydro_lines, split_other_lines, hydro_split_points


def connect_existing_duiker_to_waterline(
    hydroobject: gpd.GeoDataFrame,
    overige_watergang: gpd.GeoDataFrame,
    duiker: gpd.GeoDataFrame,
    max_distance_duiker: float = 3.0,
    min_line_length: float = 1.0,
    point_tolerance: float = 1e-9,
):
    """
    Convert connected duikers to LineStrings and
    add them to overige_watergang.
    """
    duiker = duiker.explode(
        index_parts=False
    ).reset_index(drop=True)
    
    hydroobject = hydroobject.explode(
        index_parts=False
    ).reset_index(drop=True)

    overige_watergang = overige_watergang.explode(
        index_parts=False
    ).reset_index(drop=True)

    hydroobject.geometry = hydroobject.geometry.force_2d()
    overige_watergang.geometry = overige_watergang.geometry.force_2d()
    duiker.geometry = duiker.geometry.force_2d()

    if "source" in overige_watergang.columns:
        overige_watergang = overige_watergang[
            overige_watergang["source"]=="overige_watergang"
        ]

    # Find duiker connections
    all_matches = find_duiker_connections(
        duiker_lines=duiker,
        hydro_lines=hydroobject,
        other_lines=overige_watergang,
        max_distance_duiker=max_distance_duiker,
    )
    # Step 1b: prevent one duiker from connecting
    # to the same overige_watergang on both sides
    all_matches = keep_shortest_other_line_connection(all_matches)

    # Calculate target points
    all_matches, split_points = calculate_target_geometries(
        all_matches=all_matches,
        other_lines=overige_watergang,
        hydro_lines=hydroobject,
        min_line_length=min_line_length,
    )

    # Create connected and extended duikers
    extended_duiker_lines, duiker_niet_verbonden = (
        create_extended_duikers(
            all_matches=all_matches,
            duiker_lines=duiker,
            point_tolerance=point_tolerance,
        )
    )
    
    # Split output layers
    # split_hydro_lines = hydroobject.copy()
    # split_other_lines = overige_watergang.copy()
    split_hydro_lines, split_other_lines, outflow_nodes_overig = (
        split_output_lines(
            hydro_lines=hydroobject,
            other_lines=overige_watergang,
            split_points=split_points,
            extended_duiker_lines=extended_duiker_lines,
            max_distance_duiker=max_distance_duiker,
            min_line_length=min_line_length,
        )
    )

    # Remove temporary columns
    added_columns = [
        "bronhouder",
        "beheerregister_waterschap",
        "beheerregister_derden",
        "code_waterschap",
        "is_connectie",
        "connectie_type",
        "is_duiker_extension",
        "source_line_id",
        "deelnummer",
    ]
    split_hydro_lines = split_hydro_lines.drop(
        columns=added_columns,
        errors="ignore",
    )
    split_other_lines = split_other_lines.drop(
        columns=added_columns,
        errors="ignore",
    )

    # Make codes unique after splitting
    split_other_lines = make_codes_unique(split_other_lines)
    split_hydro_lines = make_codes_unique(split_hydro_lines)
    return (
        split_hydro_lines,
        split_other_lines,
        extended_duiker_lines,
        duiker_niet_verbonden,
        outflow_nodes_overig
    )

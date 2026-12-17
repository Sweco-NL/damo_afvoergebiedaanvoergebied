import logging
import warnings
import time
from pathlib import Path

import folium
import geopandas as gpd
import networkx as nx
import numpy as np
import pandas as pd
from pydantic import ConfigDict
from shapely.geometry import LineString, Point
from itertools import combinations

from ..generator_basis import GeneratorBasis
from .add_existing_duikers import connect_existing_duiker_to_waterline, make_codes_unique
from .split_waterlines_at_objects import split_waterlines_at_objects
from ..utils.folium_map import generate_folium_map


class GeneratorNetwerk(GeneratorBasis):

    generator: str = "generator_netwerk"
    path: Path

    case_id: str = None
    case_name: str = None
    base_dir: Path = None
    waterschap: str = None

    hydroobject: gpd.GeoDataFrame = None
    overige_watergang: gpd.GeoDataFrame = None

    rws_water: gpd.GeoDataFrame = None
    outflow_nodes: gpd.GeoDataFrame = None

    hydroobject_preprocessed_0: gpd.GeoDataFrame = None
    overige_watergang_preprocessed_0: gpd.GeoDataFrame = None
    hydroobject_preprocessed_1: gpd.GeoDataFrame = None
    overige_watergang_preprocessed_1: gpd.GeoDataFrame = None

    outflow_nodes_overig: gpd.GeoDataFrame = None
    duiker_watergang: gpd.GeoDataFrame = None
    duiker_niet_verbonden: gpd.GeoDataFrame = None

    duiker: gpd.GeoDataFrame = None

    stuw: gpd.GeoDataFrame = None
    stuw_projected: gpd.GeoDataFrame = None
    sluis: gpd.GeoDataFrame = None
    sluis_projected: gpd.GeoDataFrame = None
    gemaal: gpd.GeoDataFrame = None
    gemaal_projected: gpd.GeoDataFrame = None
    vispassage: gpd.GeoDataFrame = None
    vispassage_projected: gpd.GeoDataFrame = None
    afsluitmiddel: gpd.GeoDataFrame = None
    afsluitmiddel_projected: gpd.GeoDataFrame = None

    read_results: bool = False
    write_results: bool = False

    max_distance_duikers: float = 3.0
    min_line_length: float = 1.0
    point_tolerance: float = 1e-9
    min_segment_length: float = 1.0
    max_object_line_distance: float = 7.5

    folium_map: folium.Map = None
    folium_html_path: Path = None

    def convert_known_culverts_to_waterlines(
        self, 
        max_distance_duikers: float = 3.0, 
        min_line_length: float = 1.0,
        point_tolerance: float = 1e-9,
        filter_categorie_duikers: list[int] = None,
        filter_categorie_column: str = "categorie"
    ):
        if self.duiker is None:
            return

        if filter_categorie_duikers is None:
            duikers_to_convert = self.duiker.copy()
        else:
            duikers_to_convert = self.duiker[
                self.duiker[filter_categorie_column].isin(filter_categorie_duikers)
            ].copy()

        hydroobject, overige_watergang, duiker_watergang, \
            duiker_niet_verbonden, outflow_nodes_overig = (
                connect_existing_duiker_to_waterline(
                    hydroobject=self.hydroobject,
                    overige_watergang=self.overige_watergang,
                    duiker=duikers_to_convert,
                    max_distance_duiker=max_distance_duikers,
                    min_line_length=min_line_length,
                    point_tolerance=point_tolerance,
                )
            )
        # hydroobject
        self.hydroobject_preprocessed_0 = hydroobject.copy()
        self.hydroobject = hydroobject.copy()

        # overige watergangen
        self.outflow_nodes_overig = outflow_nodes_overig.copy()
        self.duiker_watergang = duiker_watergang.copy()

        self.overige_watergang_preprocessed_0 = pd.concat(
            [overige_watergang, duiker_watergang]
        )
        self.overige_watergang = self.overige_watergang_preprocessed_0.copy()

        # duikers niet gevonden
        self.duiker_niet_verbonden = duiker_niet_verbonden.copy()

        if self.write_results:
            logging.info(
                f"     - save overige watergangen preprocessed (including culverts)"
            )
            self.export_results_to_gpkg_or_nc(list_layers=[
                "hydroobject_preprocessed_0",
                "overige_watergang_preprocessed_0",
                "duiker_niet_verbonden",
                "duiker_watergang",
                "outflow_nodes_overig"
            ])

    def split_waterlines_at_waterlevel_objects(
        self,
        min_segment_length: float = 1.0,
        max_object_line_distance: float = 7.5,
    ):
        
        USE_OBJECTS = {
            "stuw": True,
            "gemaal": True,
            "afsluitmiddel": False,
            "sluis": True,
            "vispassage": True,
        }

        split_lines, projected_objects = split_waterlines_at_objects(
            hydroobjecten=self.hydroobject,
            overige_watergangen=self.overige_watergang,
            stuw=self.stuw,
            sluis=self.sluis,
            gemaal=self.gemaal,
            vispassage=self.vispassage,
            afsluitmiddel=self.afsluitmiddel,
            use_objects=USE_OBJECTS,
            min_segment_length=min_segment_length,
            max_object_line_distance=max_object_line_distance,
        )

        # Remove columns belonging to the assigned water line
        projected_objects = projected_objects.drop(
            columns=[
                "source",
                "code",
            ],
            errors="ignore",
        )

        projected_objects = projected_objects.rename(
            columns={
                "object_code": "code",
                "_object_type": "source",
            }
        )

        if "naam" not in projected_objects.columns:
            projected_objects["naam"] = None

        projected_objects = projected_objects[
            [
                "code",
                "naam",
                "source",
                "geometry",
            ]
        ]

        stuw, sluis, gemaal, vispassage, afsluitmiddel = [
            projected_objects.loc[projected_objects["source"] == obj_type].copy()
            for obj_type in ["stuw", "sluis", "gemaal", "vispassage", "afsluitmiddel"]
        ]
        
        self.stuw_projected = stuw.copy()
        self.sluis_projected = sluis.copy()
        self.gemaal_projected = gemaal.copy()
        self.vispassage_projected = vispassage.copy()
        self.afsluitmiddel_projected = afsluitmiddel.copy()

        split_lines = make_codes_unique(
            split_lines,
        )
        if "naam" not in split_lines.columns:
            split_lines["naam"] = None

        # water_lines = split_lines[
        #     [
        #         "code",
        #         "naam",
        #         "source",
        #         "geometry",
        #         "categorie",
        #     ]
        # ].copy()
        water_lines = split_lines.copy()

        output_names = {
            "overige_watergang": (
                "overige_watergang_preprocessed_1"
            ),
            "hydroobject": (
                "hydroobject_preprocessed_1"
            ),
        }

        for bron_type, output_name in output_names.items():
            water_subset = water_lines.loc[
                water_lines["source"] == bron_type
            ].copy()

            if bron_type == "overige_watergang":
                overige_watergang = water_subset.copy()
            if bron_type == "hydroobject":
                hydroobject = water_subset.copy()

        self.hydroobject_preprocessed_1 = hydroobject.copy()
        self.overige_watergang_preprocessed_1 = overige_watergang.copy()
        self.overige_watergang = overige_watergang.copy()
        self.hydroobject = hydroobject.copy()

        if self.write_results:
            logging.info(
                f"     - save overige watergangen preprocessed (including culverts)"
            )
            self.export_results_to_gpkg_or_nc(list_layers=[
                "hydroobject_preprocessed_1",
                "overige_watergang_preprocessed_1",
                "stuw_projected",
                "sluis_projected",
                "gemaal_projected",
                "vispassage_projected",
                "afsluitmiddel_projected"
            ])

    def generate_folium_map(self, html_file_name : str = "", **kwargs):
        if html_file_name == "":
            html_file_name = self.case_id + "_netwerk"
        self.folium_map = generate_folium_map(
            self, 
            html_file_name=html_file_name, 
            **kwargs
        )

        

    

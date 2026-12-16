import logging
import time
from pathlib import Path

import folium
import geopandas as gpd
import imod
import numpy as np
import pandas as pd
import pyflwdir
import rioxarray
import xarray as xr
import networkx as nx
from geocube.api.core import make_geocube
from pydantic import ConfigDict
from rasterio.enums import Resampling
from scipy.ndimage import distance_transform_edt
from tqdm import tqdm

from ..generator_basis import GeneratorBasis
import pyflwdir
from ..utils.pyflwdir import run_pyflwdir
from ..utils.folium_map import generate_folium_map
from ..utils.general_functions import thiessen_clipped_line_buffers


def change_stroomrichting_d8_to_d16(dir_d8):
    """Change flow direction from D8 to D16."""
    dir_d16 = dir_d8.copy()
    for i, j in zip([1, 2, 4, 8, 16, 32, 64, 128], [7, 9, 11, 13, 15, 1, 3, 5]):
        dir_d16.data[dir_d8 == i] = j
    return dir_d16


def get_resolution_2d_array(dataarray, x: str = 'x', y: str = 'y', decimals=2):
    # Access the coordinates, e.g., 'x' and 'y' for a 2D grid
    x_coords = dataarray.coords[x].values
    y_coords = dataarray.coords[y].values

    # Calculate the resolution
    x_resolution = round(abs(x_coords[1] - x_coords[0]), decimals)
    y_resolution = round(abs(y_coords[1] - y_coords[0]), decimals)
    return x_resolution, y_resolution


def dataarray_from_gdf(raster, gdf, raster_name):
    raster.data = imod.prepare.rasterize(
        gdf.reset_index(drop=True), 
        column="color_id",
        like=raster,
        fill=-1,
    )
    raster.name = raster_name
    return raster


class GeneratorAfvoergebieden(GeneratorBasis):

    generator: str = "generator_afvoergebieden"

    path: Path = None
    case_id: str = None
    case_name: str = None
    dir_basisdata: str = "0_basisdata"
    dir_results: str = "1_resultaat"
    waterschap: str = None

    check_network: bool = True
    read_results: bool = False
    write_results: bool = False
    crs: int = 28992
    
    required_results: list[str] = [
        "hydroobject",
        "overige_watergang", 
        "alle_watergangen_0",
        "alle_wateren",
        "afvoergebied_0",
        "afvoergebied_0_gdf",
        "afvoergebied_1",
        "afvoergebied_1_gdf",
        "afvoergebied_2",
        "afvoergebied_2_gdf",
        "edges_hydro",
        "nodes_hydro",
        "edges_overig",
    ]

    hydroobject: gpd.GeoDataFrame = None
    overige_watergang: gpd.GeoDataFrame = None
    rws_water: gpd.GeoDataFrame = None
    outflow_nodes: gpd.GeoDataFrame = None
    snapping_distance: float = 0.05

    alle_watergangen_0: gpd.GeoDataFrame = None
    alle_watergangen_0_buffer: gpd.GeoDataFrame = None
    alle_wateren: gpd.GeoDataFrame = None
    alle_watergangen_1: gpd.GeoDataFrame = None

    topo_waterways: xr.Dataset = None
    topo_waterways_distance: xr.Dataset = None

    topo_file_name: str = None
    topo: xr.Dataset = None
    topo_filled: xr.Dataset = None
    topo_fills: xr.Dataset = None
    topo_processed: xr.Dataset = None

    method: str = "pyflwdir"
    flw: pyflwdir.FlwdirRaster = None

    topo_new_resolution: float = 5.0*5.0
    topo_smooth_distance: float = 25.0
    topo_smooth_depth: float = 0.2
    topo_burn_depth_waterways: float = 1000.0
    topo_burn_width_waterways: float = None
    topo_max_fill_depth: float = 500.0

    afvoergebied_0: xr.Dataset = None
    afvoergebied_0_gdf: gpd.GeoDataFrame = None
    afvoergebied_1: xr.Dataset = None
    afvoergebied_1_gdf: gpd.GeoDataFrame = None
    afvoergebied_2: xr.Dataset = None
    afvoergebied_2_gdf: gpd.GeoDataFrame = None
    afvoergebied_3: xr.Dataset = None
    afvoergebied_3_gdf: gpd.GeoDataFrame = None
    afvoergebied_4: xr.Dataset = None
    afvoergebied_4_gdf: gpd.GeoDataFrame = None

    edges_hydro: gpd.GeoDataFrame = None
    nodes_hydro: gpd.GeoDataFrame = None
    graph_hydro: nx.DiGraph = None

    edges_overig: gpd.GeoDataFrame = None

    edges: gpd.GeoDataFrame = None
    nodes: gpd.GeoDataFrame = None
    graph: nx.DiGraph = None

    folium_map: folium.Map = None
    folium_html_path: str = None


    def read_topo(self, file_name_topo: str = None):
        logging.info("   x read topographical data as input")
        if self.topo_type not in ["GHG", "TOPO"]:
            raise ValueError("   x topo_type must be GHG or TOPO")
        if file_name_topo is None:
            file_name_topo = self.file_name_topo
        self.topo = rioxarray.open_rasterio(Path(self.dir_path, self.dir_basisdata, file_name_topo))
        self.topo.name = self.topo_type
        if self.topo.rio.crs is None:
            self.topo = self.topo.rio.write_crs(28992)
        return self.topo
    

    def preprocess_topo(self):
        logging.info("   x preprocessing TOPO/GHG data")
        logging.info("     - resampling data to new resolution")

        if self.topo_burn_width_waterways is None:
            self.topo_burn_width_waterways = 1.5 * self.topo_new_resolution

        topo_old_resolution = get_resolution_2d_array(self.topo)[0]
        upscale_factor = topo_old_resolution / self.topo_new_resolution
        new_topo_width = int(np.ceil(self.topo.rio.width * upscale_factor))
        new_topo_height = int(np.ceil(self.topo.rio.height * upscale_factor))

        self.topo_processed = self.topo.rio.reproject(
            self.topo.rio.crs,
            shape=(new_topo_height, new_topo_width),
            resampling=Resampling.bilinear,
        )
        self.topo_processed.name = "topo_processed"

        logging.info("     - select waterways and add depth at waterways")

        # combine all waterways and filter on order_no
        if "order_edge_no" in self.edges.columns:
            edges = self.edges[["code", "order_edge_no", "edge_id", "geometry"]].reset_index(drop=True)
            edges = edges[edges["order_edge_no"]>-1]
        else:
            edges = self.edges[["code", "edge_id", "geometry"]].reset_index(drop=True)

        self.alle_watergangen_0 = edges[["code", "edge_id", "geometry"]].reset_index(drop=True)

        # # do the same for the other waterways and combine
        if self.edges_overig is not None:
            self.alle_watergangen_0 = pd.concat([
                self.alle_watergangen_0,
                self.edges_overig[["code", "edge_id", "geometry"]]
            ]).reset_index(drop=True)
        # add depth
        self.alle_watergangen_0["depth_waterways"] = self.topo_smooth_depth

        logging.info("     - give each waterway an unique id")
        # create buffer around waterways to burn into topo
        self.alle_watergangen_0["color_id"] = np.random.shuffle(np.arange(len(self.alle_watergangen_0)))
        self.alle_watergangen_0_buffer = thiessen_clipped_line_buffers(
            lines=self.alle_watergangen_0,
            id_column="code",
            buffer_distance=self.topo_burn_width_waterways,
        )

        # combine with rws-water
        if self.rws_water is None:
            self.alle_wateren = self.alle_watergangen_0.copy()
        else:
            rws_water = self.rws_water.rename({
                "rws_code": "code",
            })
            rws_water["edge_id"] = len(self.alle_watergangen_0) + rws_water.reset_index(drop=True).index + 1
            rws_water["color_id"] = np.random.shuffle(np.arange(len(rws_water)))
            self.alle_wateren = pd.concat([
                rws_water,
                self.alle_watergangen_0_buffer,
            ])
        self.alle_wateren["depth_waterways"] = self.topo_smooth_depth

        topo_waterways = make_geocube(
            vector_data=self.alle_wateren,
            measurements=["depth_waterways"],
            like=self.topo_processed,
        )["depth_waterways"].fillna(0.0)
        topo_waterways_burned = topo_waterways.copy()
        topo_waterways_burned.data[topo_waterways_burned.data>0.0] = self.topo_burn_depth_waterways

        if self.topo_smooth_distance > 0.0 and self.topo_smooth_depth > 0.0:
            logging.info("     - calculate distance to waterways to add depth")
            topo_waterways_distance = distance_transform_edt(
                topo_waterways==0.0, 
                sampling=2.0,
            )
            topo_waterways_distance = xr.DataArray(
                topo_waterways_distance, 
                dims=topo_waterways.dims, 
                coords=topo_waterways.coords
            )
            topo_waterways = self.topo_smooth_depth * 0.5**(topo_waterways_distance / self.topo_smooth_distance)
            topo_waterways.data[topo_waterways.data<0.001] = 0.0
            self.topo_processed.data = self.topo_processed.data - topo_waterways.data

        self.topo_processed.data = self.topo_processed.data - topo_waterways_burned.data
        
        if self.write_results:
            self.export_results_to_gpkg_or_nc(
                list_layers=[
                    "alle_watergangen_0", 
                    "alle_watergangen_0_buffer", 
                    "alle_wateren", 
                    # "topo_processed"
                ]
            )
        return self.topo_processed


    def generate_afvoergebied(self):
        logging.info("   x generate drainage units for each waterway")

        # create raster with unique id of each waterway
        logging.info("     - convert waterways to raster with unique id for each waterway")
        if self.alle_wateren is None or self.topo_processed is None:
            raise ValueError("   x run preprocess_topo to preprocess the data")

        self.afvoergebied_0 = make_geocube(
            vector_data=self.alle_wateren,
            measurements=["edge_id"],
            like=self.topo_processed,
        )["edge_id"].fillna(-1)
        self.afvoergebied_0.name = "afvoergebied_0"
        self.afvoergebied_0.attrs["_FillValue"] = -1
        
        # PYFLWDIR
        if self.method == "pyflwdir":
            logging.info("     - run pyflwdir to create drainage units (basins)")
            flw_pyflwdir = pyflwdir.from_dem(
                data=self.topo_processed.data[0],
                nodata=self.topo_processed._FillValue,
                transform=self.topo_processed.rio.transform(),
                latlon=False,
                max_depth=self.topo_max_fill_depth,
            )
            self.flw = flw_pyflwdir
            
            idx = self.afvoergebied_0.astype(np.int32).data.flatten()
            idxs = np.where(idx > 0)[0]
            ids = idx[idx > 0]

            self.afvoergebied_0 = xr.DataArray(
                self.flw.basins(
                    idxs=idxs,
                    ids=ids
                ),
                dims=("y", "x"),
                coords={
                    "y": self.topo_processed.y, 
                    "x": self.topo_processed.x
                },
                name="afvoergebied_0",
            )

        else:
            raise ValueError("method wrong. only pyflwdir available")

        self.afvoergebied_0_gdf = None

        logging.info(f"     - polygonize rasters to polygons")
        if self.afvoergebied_0.dims == ("y", "x"):
            gdf = imod.prepare.polygonize(self.afvoergebied_0)
        else:
            gdf = imod.prepare.polygonize(self.afvoergebied_0[0])

        gdf = gdf.rename(columns={"value": "edge_id"})
        gdf["edge_id"] = gdf["edge_id"].astype(int)
        gdf = gdf.dissolve(by="edge_id", aggfunc="first").reset_index()
        gdf = gdf.set_crs(self.hydroobject.crs)
        random_color_id = np.random.randint(0, 25, size=len(gdf))
        gdf["color_id"] = random_color_id

        gdf["drainage_unit_area"] = gdf["geometry"].area
        gdf = gdf.explode().reset_index(drop=True)
        gdf["part_count"] = gdf[["edge_id"]].groupby("edge_id").transform("count").reset_index()
        gdf = gdf[gdf["edge_id"] > -1]
        gdf = gdf.dissolve(by="edge_id").reset_index()

        gdf = gdf.merge(
            self.alle_watergangen_0[["code", "edge_id"]],
            how="left",
            on="edge_id",
        )

        self.afvoergebied_0_gdf = gdf.copy()

        if self.write_results:
            self.export_results_to_gpkg_or_nc(
                list_layers=[
                    "afvoergebied_0",
                    "afvoergebied_0_gdf",
                ]
            )
        return self.afvoergebied_0


    def aggregate_afvoergebied_tot_stroomgebied_1(self):
        self.afvoergebied_1 = None
        self.afvoergebied_1_gdf = None
        self.afvoergebied_2 = None
        self.afvoergebied_2_gdf = None

        logging.info("   x aggregation/lumping of drainage units: aggregate 'overige watergangen'")
        logging.info("     - define new drainage_unit_ids for all 'overige watergangen'")

        if "order_code" not in self.edges_hydro.columns:
            logging.error("     - no 'order_code' in edges. First generate order_code before aggregation")
            return None

        self.edges_hydro["downstream_edges"] = self.edges_hydro["code"]
        if self.edges_overig is not None:
            alle_watergangen_1 = self.alle_watergangen_0.merge(
                pd.concat([
                    self.edges_hydro[["code", "downstream_edges", "order_code"]], 
                    self.edges_overig[["code", "downstream_edges", "downstream_order_code"]]
                ]),
                how="left",
                on="code"
            )
        else:
            alle_watergangen_1 = self.alle_watergangen_0.merge(
                self.edges_hydro[["code", "downstream_edges", "order_code"]],
                how="left",
                on="code"
            )
            alle_watergangen_1["downstream_order_code"] = alle_watergangen_1["order_code"]

        alle_watergangen_1["order_code"] = alle_watergangen_1["order_code"].fillna(alle_watergangen_1["downstream_order_code"])
        alle_watergangen_1 = alle_watergangen_1[alle_watergangen_1["downstream_edges"] != ''].copy()
        alle_watergangen_1 = alle_watergangen_1[alle_watergangen_1["order_code"] != ''].copy()
        self.alle_watergangen_1 = alle_watergangen_1.copy()

        if self.write_results:
            self.export_results_to_gpkg_or_nc(
                list_layers=[
                    "alle_watergangen_1"
                ]
            )
        
        logging.info(f"     - aggregate sub drainage units: replace {len(alle_watergangen_1)} drainage_unit_ids")
        self.afvoergebied_1_gdf = self.afvoergebied_0_gdf.merge(
            self.alle_watergangen_1.drop(columns=["color_id", "code", "geometry"]),
            how="left",
            on="edge_id"
        )
        
        self.afvoergebied_1_gdf["downstream_order_code"] = self.afvoergebied_1_gdf["downstream_order_code"].fillna("")
        self.afvoergebied_1_gdf = self.afvoergebied_1_gdf.sort_values("downstream_order_code", ascending=True)
        self.afvoergebied_2_gdf = (
            self.afvoergebied_1_gdf
            .dissolve(by="downstream_edges")
            .drop(columns="downstream_order_code")
            .reset_index()
        )

        if self.write_results:
            self.export_results_to_gpkg_or_nc(
                list_layers=[
                    "afvoergebied_1_gdf",
                    "afvoergebied_2_gdf",
                ]
            )

        self.afvoergebied_1 = self.afvoergebied_0.copy()
        self.afvoergebied_1 = dataarray_from_gdf(
            self.afvoergebied_1, 
            self.afvoergebied_1_gdf, 
            "afvoergebied_1"
        )
        self.afvoergebied_2 = self.afvoergebied_0.copy()
        self.afvoergebied_2 = dataarray_from_gdf(
            self.afvoergebied_2, 
            self.afvoergebied_2_gdf, 
            "afvoergebied_2"
        )

        if self.write_results:
            self.export_results_to_gpkg_or_nc(
                list_layers=[
                    "afvoergebied_1",
                    "afvoergebied_2",
                ]
            )
        return self.afvoergebied_2_gdf


    def aggregate_afvoergebied_tot_stroomgebied_2(self):
        self.afvoergebied_3 = None
        self.afvoergebied_3_gdf = None
        self.afvoergebied_4 = None
        self.afvoergebied_4_gdf = None

        logging.info("   x aggregation/lumping of drainage units to basins")
        logging.info("     - aggregate sub drainage units to basins (level 3 and 4)")
        self.afvoergebied_3_gdf = self.afvoergebied_2_gdf.dissolve(by="order_code").reset_index()
        random_color_id = np.random.randint(0, 25, size=len(self.afvoergebied_3_gdf))
        self.afvoergebied_3_gdf["color_id"] = random_color_id
        self.afvoergebied_3_gdf["order_code_no"] = self.afvoergebied_3_gdf.order_code.str[:6]

        self.afvoergebied_4_gdf = self.afvoergebied_3_gdf.dissolve("order_code_no").reset_index()
        random_color_id = np.random.randint(0, 25, size=len(self.afvoergebied_4_gdf))
        self.afvoergebied_4_gdf["color_id"] = random_color_id

        if self.write_results:
            self.export_results_to_gpkg_or_nc(
                list_layers=[
                    "afvoergebied_3_gdf",
                    "afvoergebied_4_gdf",
                ]
            )

        self.afvoergebied_3 = self.afvoergebied_0.copy()
        self.afvoergebied_3 = dataarray_from_gdf(
            self.afvoergebied_3, 
            self.afvoergebied_3_gdf, 
            "afvoergebied_3"
        )

        self.afvoergebied_4 = self.afvoergebied_0.copy()
        self.afvoergebied_4 = dataarray_from_gdf(
            self.afvoergebied_4, 
            self.afvoergebied_4_gdf, 
            "afvoergebied_4"
        )

        if self.write_results:
            self.export_results_to_gpkg_or_nc(
                list_layers=[
                    "afvoergebied_3",
                    "afvoergebied_4",
                ]
            )
        return self.afvoergebied_4_gdf


    def generate_folium_map(self, html_file_name:str="", **kwargs):
        if html_file_name == '':
            html_file_name = self.case_id + "_afvoergebied"
        self.folium_map = generate_folium_map(
            self, 
            html_file_name=html_file_name, 
            **kwargs
        )
        return self.folium_map

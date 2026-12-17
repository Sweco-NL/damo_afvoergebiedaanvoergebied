import logging
import time
from pathlib import Path

from .generator_netwerk import GeneratorNetwerk
from ..generator_duikers import _format_duration

def run_generator_netwerk(
    path: Path,
    create_html_map: bool = False,
    open_html_map: bool = False,
) -> GeneratorNetwerk:
    """Run Generator Network (Netwerkgenerator)

    Parameters
    ----------
    config : dict
        Configuration dictionary containing settings for the network generation.
    create_html_map : bool, optional
        Whether to create an HTML map of the generated network, by default False
    open_html_map : bool, optional
        Whether to automatically open the HTML map after creation, by default False

    Returns
    -------
    GeneratorNetwerk
        An instance of the GeneratorNetwerk including basisdata and results
    """
    start_time = time.perf_counter()
    netwerk_generator = GeneratorNetwerk(path=path)
    
    # Generate the network based on the provided configuration
    netwerk_generator.convert_known_culverts_to_waterlines()

    logging.info(f"   x Adding culverts to network finished in {round(time.perf_counter() - start_time, 3)} seconds")

    netwerk_generator.split_waterlines_at_waterlevel_objects()

    logging.info(f"   x Waterline splitting finished in {round(time.perf_counter() - start_time, 3)} seconds")
    
    # create map
    if create_html_map:
        netwerk_generator.generate_folium_map(open_html_map=open_html_map)

    logging.info(
        f"   x Case finished in "
        f"{_format_duration(time.perf_counter() - start_time)}"
    )
    
    return netwerk_generator
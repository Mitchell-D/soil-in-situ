import pandas as pd
import numpy as np
import zarr
from pathlib import Path
from datetime import datetime

from plotting import plot_timeseries

if __name__=="__main__":
    zarr_path = Path("data/ismn_19900101_20261202.zarr")
    fig_dir = Path("figures/timeseries")

    start_time = None
    end_time = None

    plot_networks = [
        "ARM",
        "SCAN",
        "USCRN",
        ]

    plot_stations = None

    fig_spec = {
        "figsize":(16,9),
        "share_x":True,
        "title":"{network_id} {station_id} ({start_time} - {end_time})",
        "constrained_layout":False,
        }

    x_spec = {
        "label":"Time",
        "formatter":None,
        "rotation":-45,
        }

    pane_spec = [
        {
            "title":"2m Temperature (°C)",
            "height_ratio":1,
            "y_groups":[
                {
                    "label":"2m Temp (°C)",
                    "color":"red",
                    "tick_position":"left",
                    "series":[
                        {
                            "key":"tair_0_0",
                            "label":"2m Temperature (°C)",
                            "color":"red",
                            "linestyle":"-",
                            "linewidth":1.8,
                            }
                        ],
                    },
                ],
            },
        {
            "title":"Precipitation (mm)",
            "height_ratio":1,
            "y_groups":[
                {
                    "label":"Precip (mm)",
                    "color":"blue",
                    "tick_position":"left",
                    "series":[
                        {
                            "key":"prcp_0_0",
                            "label":"Precipitation (mm)",
                            "color":"blue",
                            "linestyle":"-",
                            "linewidth":1.8,
                            }
                        ],
                    },
                ],
            },
        {
            "title":"Soil Temperature",
            "height_ratio":2,
            "y_groups":[
                {
                    "label":"Soil Temperature",
                    "color":"black",
                    "tick_position":"left",
                    "series":[
                        {
                            "key":"tsoil_0_0",
                            "label":"Soil Temperature (Layer 1)",
                            "color":"green",
                            "linestyle":"-",
                            "linewidth":1.8,
                            },
                        {
                            "key":"tsoil_1_0",
                            "label":"Soil Temperature (Layer 2)",
                            "color":"brown",
                            "linestyle":"-",
                            "linewidth":1.8,
                            },
                        {
                            "key":"tsoil_2_0",
                            "label":"Soil Temperature (Layer 3)",
                            "color":"orange",
                            "linestyle":"-",
                            "linewidth":1.8,
                            },
                        {
                            "key":"tsoil_3_0",
                            "label":"Soil Temperature (Layer 4)",
                            "color":"red",
                            "linestyle":"-",
                            "linewidth":1.8,
                            },
                        {
                            "key":"tsoil_4_0",
                            "label":"Soil Temperature (Layer 5)",
                            "color":"gray",
                            "linestyle":"-",
                            "linewidth":1.8,
                            },
                        ],
                    },
                ],
            },
        {
            "title":"Soil Moisture",
            "height_ratio":2,
            "y_groups":[
                {
                    "label":"Soil Moisture",
                    "color":"black",
                    "tick_position":"left",
                    "series":[
                        {
                            "key":"soilm_0_0",
                            "label":"Soil Moisture (Layer 1)",
                            "color":"green",
                            "linestyle":"-",
                            "linewidth":1.8,
                            },
                        {
                            "key":"soilm_1_0",
                            "label":"Soil Moisture (Layer 2)",
                            "color":"brown",
                            "linestyle":"-",
                            "linewidth":1.8,
                            },
                        {
                            "key":"soilm_2_0",
                            "label":"Soil Moisture (Layer 3)",
                            "color":"orange",
                            "linestyle":"-",
                            "linewidth":1.8,
                            },
                        {
                            "key":"soilm_3_0",
                            "label":"Soil Moisture (Layer 4)",
                            "color":"red",
                            "linestyle":"-",
                            "linewidth":1.8,
                            },
                        {
                            "key":"soilm_4_0",
                            "label":"Soil Moisture (Layer 5)",
                            "color":"gray",
                            "linestyle":"-",
                            "linewidth":1.8,
                            },
                        ],
                    },
                ],
            },
        ]

    """ ------------( end normal configuration )------------ """

    zgrp = zarr.open(zarr_path, mode="r")

    plot_network_stations = []
    for nk in plot_networks:
        for sk in zgrp[nk].keys():
            if plot_stations is None or sk in plot_stations:
                plot_network_stations.append((nk, sk))

    for (nk, sk) in sorted(plot_network_stations):
        pp = f"/{nk}/{sk}"
        zstn = zgrp[pp]
        vkeys = []
        for pane in pane_spec:
            for ygroup in pane["y_groups"]:
                for series in ygroup["series"]:
                    vkeys.append(series["key"])
        vlabels = zstn.attrs["labels"]
        vlabels,vixs = zip(*[
            (vk,vlabels.index(vk))
            for vk in vkeys if vk in vlabels
            ])
        times = zstn["times"][...].astype(datetime)
        tmp_start_time = times[0] if start_time is None else start_time
        tmp_end_time = times[-1] if end_time is None else end_time
        tix0 = np.argmin(np.abs(times-tmp_start_time))
        tixf = np.argmin(np.abs(times-tmp_end_time))

        if tix0 == tixf:
            print(f"skipping out-of-range station: {nk} {sk}")

        x = zstn["data"][tix0:tixf+1][:,vixs]
        df = pd.DataFrame({vk:x[:,vix] for vix,vk in enumerate(vlabels)})
        df["times"] = times[tix0:tixf+1]
        df = df.set_index("times")

        ts0 = times[tix0].strftime("%Y-%m-%d %Hz")
        tsf = times[tixf].strftime("%Y-%m-%d %Hz")
        tmp_fig_spec = fig_spec.copy()
        tmp_fig_spec["title"] = tmp_fig_spec["title"].format(
            network_id=nk,
            station_id=sk,
            start_time=ts0,
            end_time=tsf,
            )
        plot_timeseries(
            data=df,
            plot_spec={
                "figure":tmp_fig_spec,
                "x":x_spec,
                "panes":pane_spec,
                },
            fig_path=fig_dir.joinpath(f"timeseries_{nk}_{sk}_{ts0}_{tsf}.png"),
            )

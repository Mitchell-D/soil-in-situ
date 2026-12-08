import pandas as pd
import numpy as np
import zarr
from pathlib import Path
from datetime import datetime

from plotting import plot_timeseries

if __name__=="__main__":
    zarr_path = Path("data/ismn_19900101_20261202.zarr")
    #fig_dir = Path("figures/timeseries/all")
    #fig_dir = Path("figures/timeseries/southeast")
    fig_dir = Path("figures/timeseries/southeast-spring-2026")

    #start_time = None
    #end_time = None
    start_time = datetime(2026, 3, 1)
    end_time = datetime(2026, 5, 31)

    lat_range = (24.607, 39.478)
    lon_range = (-94.148, -73.233)

    plot_networks = [
        "ARM",
        "SCAN",
        "USCRN",
        ]

    #plot_stations = None
    plot_stations = [
        "Blackville-3-W",
        "Brewton-3-NNE",
        "Clanton-2-NE",
        "Crossville-7-NW",
        "Gainesville-2-NE",
        "Newton-5-ENE",
        "Selma-13-WNW",
        "Watkinsville-5-SSE",
        ]

    save_figure = False
    show_figure = True

    fig_spec = {
        "figsize":(16,9),
        "share_x":True,
        "title":"{network_id} {station_id} " + \
                "({start_time} - {end_time}; {coords})",
        "constrained_layout":False,
        }

    x_spec = {
        "label":"Time",
        "formatter":None,
        "rotation":-45,
        }

    pane_spec = [
        #{
        #    "title":"2m Temperature (°C)",
        #    "height_ratio":1,
        #    "y_groups":[
        #        {
        #            "label":"2m Temp (°C)",
        #            "color":"red",
        #            "tick_position":"left",
        #            "series":[
        #                {
        #                    "key":"tair_0_0",
        #                    "label":"2m Temperature (°C)",
        #                    "color":"red",
        #                    "linestyle":"-",
        #                    "linewidth":1.8,
        #                    }
        #                ],
        #            },
        #        ],
        #    },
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
            "title":"Soil Moisture",
            "height_ratio":2,
            "y_groups":[
                {
                    "label":"Soil Moisture",
                    "limit":[0, .6],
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
        {
            "title":"Soil Moisture Variance (24hr)",
            "height_ratio":2,
            "y_groups":[
                {
                    "label":"Soil Temperature",
                    "color":"black",
                    "tick_position":"left",
                    "series":[
                        {
                            "key":"vsoilm_0_0",
                            "label":"Soil Moisture Variance (Layer 1)",
                            "color":"green",
                            "linestyle":"-",
                            "linewidth":1.8,
                            },
                        {
                            "key":"vsoilm_1_0",
                            "label":"Soil Moisture Variance (Layer 2)",
                            "color":"brown",
                            "linestyle":"-",
                            "linewidth":1.8,
                            },
                        {
                            "key":"vsoilm_2_0",
                            "label":"Soil Moisture Variance (Layer 3)",
                            "color":"orange",
                            "linestyle":"-",
                            "linewidth":1.8,
                            },
                        {
                            "key":"vsoilm_3_0",
                            "label":"Soil Moisture Variance (Layer 4)",
                            "color":"red",
                            "linestyle":"-",
                            "linewidth":1.8,
                            },
                        {
                            "key":"vsoilm_4_0",
                            "label":"Soil Moisture Variance (Layer 5)",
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
        coords = zstn.attrs["latlon"]
        if not (lat_range[0] <= coords[0] <= lat_range[1]):
            continue
        if not (lon_range[0] <= coords[1] <= lon_range[1]):
            continue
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
        ## remove data not flagged as good
        flags = zstn["flags"][tix0:tixf+1][:,vixs,0]
        for i in range(flags.shape[1]):
            x[flags[:,i] != "G", i] = np.nan
        df = pd.DataFrame({vk:x[:,vix] for vix,vk in enumerate(vlabels)})
        df["times"] = times[tix0:tixf+1]
        df = df.set_index("times")

        ## calculate 24hr soil moisture variance
        m_precip = (df["prcp_0_0"] > 0.1).to_numpy()
        m_precip = np.any(
            np.lib.stride_tricks.sliding_window_view(m_precip, (24,)),
            axis=1,
            )
        m_precip = np.concatenate([np.full(23, True), m_precip])
        print(m_precip.shape)
        for vix,vk in enumerate(vlabels):
            vn,dix,nix = vk.split("_")
            if vn != "soilm":
                continue
            if x.shape[0] <= 24:
                continue
            tmpx = x[:,vix]
            tmpx = np.concatenate([[np.nan], np.diff(tmpx)])
            tmpx = np.lib.stride_tricks.sliding_window_view(tmpx, (24,))
            tmpx = np.nanvar(tmpx, axis=1)
            tmpx = np.concatenate([np.full(23, np.nan), tmpx])
            tmpx[m_precip] = np.nan
            df[vk][tmpx > .0005] = np.nan
            df[f"vsoilm_{dix}_{nix}"] = tmpx

        ts0 = times[tix0].strftime("%Y-%m-%d")
        tsf = times[tixf].strftime("%Y-%m-%d")
        tmp_fig_spec = fig_spec.copy()
        tmp_fig_spec["title"] = tmp_fig_spec["title"].format(
            network_id=nk,
            station_id=sk,
            start_time=ts0,
            end_time=tsf,
            coords=coords,
            )
        fig_path = None if not save_figure else \
            fig_dir.joinpath(f"timeseries_{nk}_{sk}_{ts0}_{tsf}.png")
        plot_timeseries(
            data=df,
            plot_spec={
                "figure":tmp_fig_spec,
                "x":x_spec,
                "panes":pane_spec,
                },
            fig_path=fig_path,
            show=show_figure,
            )

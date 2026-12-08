import pandas as pd
import numpy as np
import zarr
from pathlib import Path
from datetime import datetime

from plotting import plot_timeseries

if __name__=="__main__":
    zarr_path = Path("data/ismn-samples.zarr")
    #fig_dir = Path("figures/timeseries/all")
    #fig_dir = Path("figures/timeseries/southeast")
    fig_dir = Path("figures/samples/")

    plot_sample_set = "samples-southeast-17h-0"
    fig_dir = fig_dir.joinpath(plot_sample_set)

    plot_networks = [
        "ARM",
        "SCAN",
        "USCRN",
        ]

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
    plot_stations = None

    seed = 200007221750
    plot_num_samples = 6

    save_figure = True
    show_figure = False

    fig_spec = {
        "figsize":(16,9),
        "share_x":True,
        "title":"{station_id} {coords} sample: {sample_index}",
        "constrained_layout":False,
        }

    x_spec = {
        "label":"Time",
        "formatter":None,
        "rotation":-45,
        }

    sensor_colors = [
        "red", "green", "orange", "cyan", "magenta", "gold", "maroon",
        "slategrey", "navy", "black", "sandybrown", "palegreen",
        ]

    """ ------------( end normal configuration )------------ """

    fig_dir.mkdir(parents=True, exist_ok=True)

    rng = np.random.default_rng(seed=seed)

    zgrp = zarr.open(zarr_path, mode="r")

    plot_keys = []
    for nsk in zgrp[plot_sample_set].keys():
        nk,sk = nsk.split("_")
        if not plot_networks is None and nk not in plot_networks:
            continue
        if not plot_stations is None and sk not in plot_stations:
            continue
        plot_keys.append(nsk)

    for nsk in plot_keys:
        zstn = zgrp[plot_sample_set][nsk]
        coords = zstn.attrs["latlon"]
        vlabels = zstn.attrs["labels"]

        ## extract the data for a given number of samples
        nsamples = min(zstn["data"].shape[0], plot_num_samples)
        sixs = rng.choice(zstn["data"].shape[0], size=nsamples, replace=False)
        data = zstn["data"][...][sixs]
        times = zstn["times"][...][sixs]

        ## collect precip and soil moisture data (ordered by depth)
        precip = data[..., vlabels.index("prcp_0_0")]
        soilm_by_depth = {}
        for vix,vk in enumerate(vlabels):
            if vk.split("_")[0] != "soilm":
                continue
            d = zstn.attrs["sensor_depths"][vk]
            if d not in soilm_by_depth.keys():
                soilm_by_depth[d] = []
            soilm_by_depth[d].append(vk)

        pane_spec = [
            {
                "title":"Precipitation (mm)",
                "height_ratio":1,
                "y_groups":[
                    {
                        "label":"Precip (mm)",
                        "color":"blue",
                        "tick_position":"left",
                        "limits":[0, 20],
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
            ]

        for d,sdata in sorted(soilm_by_depth.items(), key=lambda v:v[0]):
            pane_spec.append({
                "title":f"Soil Moisture ({d*100} cm)",
                "height_ratio":1,
                "y_groups":[{
                    "label":f"VSM ({d*100} cm)",
                    "color":"black",
                    "tick_position":"left",
                    "limits":[0., .6],
                    "series":[
                        {
                            "key":vk,
                            "label":vk,
                            "color":sensor_colors[cix],
                            "linestyle":"-",
                            "linewidth":1.2,
                            }
                        for cix,vk in enumerate(sdata)
                        ],
                    }],
                })

        for six in range(nsamples):
            tmp_fig_spec = fig_spec.copy()
            tmp_fig_spec["title"] = tmp_fig_spec["title"].format(
                    station_id=nsk.replace("_", " "),
                    sample_index=sixs[six],
                    coords=tuple(coords),
                    )
            fig_path = None if not save_figure else \
                fig_dir.joinpath(
                    f"sample_{plot_sample_set}_{nsk}_{sixs[six]}.png"
                    )
            df = pd.DataFrame({
                vk:data[six,:,vix]
                for vix,vk in enumerate(vlabels)
                })
            df["times"] = times[six]
            df = df.set_index("times")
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

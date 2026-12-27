import React, {Component} from 'react';
import {useTheme} from "@mui/material";

import Plot from "./Plot";

// Not using TypeScript, as plotly is not TypeScript :(

// The plot in the colours of the theme it sits in, so it reads in the dark mode too
function MultiLinePlotWrapper(props) {
    const theme = useTheme();
    return <MultiLinePlot {...props} dark={theme.palette.mode === "dark"} fontColor={theme.palette.text.secondary}/>;
}

class MultiLinePlot extends Component {
    render() {
        let layout = {};

        if (this.props.grid_scan === true) {
            layout = {
                xaxis: {
                    title: {text: this.props.xaxis},
                    showgrid: false,
                    range: [0, this.props.range_x]
                },
                yaxis: {
                    title: {text: this.props.yaxis},
                    // autorange: "reversed",
                    showgrid: false,
                    range: [0, this.props.range_y]
                },
                uirevision: true
            }
        } else {
            layout = {
                xaxis: {
                    title: {text: this.props.xaxis},
                    showgrid: true,
                    autorange: true,
                    range: undefined
                },
                yaxis: {
                    title: {text: this.props.yaxis},
                    autorange: true,
                    showgrid: true,
                    range: undefined
                },
                uirevision: true
            }
        }

        const grid = this.props.dark ? "rgba(255,255,255,.12)" : "#eee";
        layout.paper_bgcolor = "rgba(0,0,0,0)";
        layout.plot_bgcolor = "rgba(0,0,0,0)";
        layout.font = {color: this.props.fontColor};
        layout.xaxis.gridcolor = grid;
        layout.xaxis.zerolinecolor = grid;
        layout.yaxis.gridcolor = grid;
        layout.yaxis.zerolinecolor = grid;

        return <Plot
            style={{width: "100%", height: "100%"}}
            data={this.props.data}
            layout={layout}
            config = {{responsive: true}}
        />;

    }
}

export default MultiLinePlotWrapper;
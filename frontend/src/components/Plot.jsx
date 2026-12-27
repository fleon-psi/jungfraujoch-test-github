// Custom react-plotly.js component built on the cartesian-only Plotly bundle.
// The app only renders "scatter" and "heatmap" traces, both of which live in
// the cartesian bundle, so we avoid pulling in the full plotly.js (3D/gl,
// mapbox, geo, ...) which dominates the JS payload.
// Not using TypeScript, as plotly is not TypeScript :(

import {useEffect, useRef} from "react";
import reactPlotlyFactory from "react-plotly.js/factory";
import Plotly from "plotly.js-cartesian-dist-min";

// react-plotly.js is CommonJS (exports.default); in a "type": "module" package Vite 8 gives the default
// import as its module.exports, as Node does, so the factory is the .default of that - and the import
// itself where an interop has already unwrapped it.
const PlotlyPlot = (reactPlotlyFactory.default ?? reactPlotlyFactory)(Plotly);

// Plotly's `responsive` config follows the window only; a plot's own box also changes when the
// drawer opens or closes, so the plot is redrawn to its box whenever that resizes.
function Plot(props) {
    const observer = useRef(null);
    useEffect(() => () => observer.current?.disconnect(), []);
    const onInitialized = (figure, graphDiv) => {
        observer.current?.disconnect();
        // a hidden plot cannot be resized: Plotly rejects, and the redraw comes with the next data
        observer.current = new ResizeObserver(() => Plotly.Plots.resize(graphDiv).catch(() => {}));
        observer.current.observe(graphDiv);
        props.onInitialized?.(figure, graphDiv);
    };
    return <PlotlyPlot {...props} onInitialized={onInitialized}/>;
}

export default Plot;

/*
 * SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import { StrictMode } from "react";
import { createRoot } from "react-dom/client";
import { QueryClient, QueryClientProvider } from "@tanstack/react-query";
import App from "./App";
import { client } from "./client/client.gen";
import { getToken, noteResponse } from "./auth";

// Talk to the same origin that serves the frontend (was OpenAPI.BASE='').
// `auth` supplies the dataset token to the operations the API marks bearerAuth.
client.setConfig({ baseUrl: '', auth: () => getToken() });
client.interceptors.response.use((response) => { noteResponse(response); return response; });

const queryClient = new QueryClient({
    defaultOptions: {
        queries: { retry: false, refetchOnWindowFocus: false },
    },
});

const rootElement = document.getElementById("root");

// New as of React v18.x
const root = createRoot(rootElement!);

root.render(
    <StrictMode>
        <QueryClientProvider client={queryClient}>
            <App />
        </QueryClientProvider>
    </StrictMode>
);

/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import { defineConfig } from '@hey-api/openapi-ts';

export default defineConfig({
    input: '../broker/jfjoch_api.yaml',
    output: {
        path: 'src/client',
    },
    plugins: [
        '@hey-api/client-fetch',
        {
            name: '@hey-api/typescript',
            case: 'preserve',
            enums: { mode: 'javascript' },
        },
        '@hey-api/sdk',
        '@tanstack/react-query',
        'zod',
    ],
});

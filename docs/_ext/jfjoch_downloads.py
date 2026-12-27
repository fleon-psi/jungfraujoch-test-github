# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only

"""Download buttons for the release archives, versioned from Sphinx's own ``release``.

``.. jfjoch-downloads:: rugnux`` (or ``viewer``) renders one card per platform with a button per
archive. Every link is built from the version Sphinx was configured with (``release`` in
docs/conf.py, which update_version.sh rewrites from VERSION), so no version string on the page is
maintained by hand. The page's script (_static/jfjoch_downloads.js) then asks the Gitea API for the
release tagged with that same version and checks the buttons against its assets (URL, size, and
which platforms it lacks); later releases never move the links.

The asset names follow CPack's naming in CMakeLists.txt; the regular expressions are what the
script matches against the release's asset list, written loosely enough to survive a CUDA major
bump.
"""

import pathlib
import shutil

from docutils import nodes
from docutils.parsers.rst import Directive

RELEASES = "https://gitea.psi.ch/mx/jungfraujoch/releases"

# docs/landing/: the front page, rendered from its template into the output root as index.html at
# the end of the build (write_landing below), with the same download blocks as the Sphinx pages.
LANDING_FILES = ("landing.css", "landing.js", "hero_live_light.webp", "hero_live_dark.webp", "psi.png",
                 "paper_rugnux_fig.webp", "paper_jsr.webp", "paper_jac.webp")

# program -> [(platform, requirements, [(label, asset name with {v}, regex for the live lookup)])]
# The first button of a platform is the recommended one and is drawn filled.
PROGRAMS = {
    "rugnux": [
        ("Linux",
         "x86-64 with AVX2 (Intel Haswell / AMD Zen or newer), any distribution from RHEL 8 on. "
         "For the GPU: an NVIDIA driver, 525.60 or newer; no CUDA toolkit. "
         "Arm 64: NVIDIA GH200 and DGX Spark, glibc 2.39 or newer.",
         [("GPU, CUDA 12", "rugnux-{v}-linux-x86_64-cuda12.tgz", r"^rugnux-.*-linux-x86_64-cuda\d+\.tgz$"),
          ("CPU only", "rugnux-{v}-linux-x86_64-cpu.tgz", r"^rugnux-.*-linux-x86_64-cpu\.tgz$"),
          ("Arm 64, GPU, CUDA 13", "rugnux-{v}-linux-aarch64-cuda13.tgz", r"^rugnux-.*-linux-aarch64-cuda\d+\.tgz$")]),
        ("macOS",
         "Apple Silicon (M1 or newer), macOS 13 Ventura or newer. CPU, with Bragg integration and "
         "molecular replacement on the Apple GPU; there is no CUDA on macOS. Intel Macs are not "
         "supported.",
         [("Apple Silicon", "rugnux-{v}-macos-arm64-cpu.tgz", r"^rugnux-.*-macos-arm64-.*\.tgz$")]),
        ("Windows",
         "64-bit Windows with AVX (built and verified on Windows 11). For the GPU: an NVIDIA R580 "
         "driver or newer; no CUDA toolkit. Unpack the archive and run bin\\rugnux.exe.",
         [("GPU, CUDA 13", "rugnux-{v}-win64-cuda13.zip", r"^rugnux-.*-win64-cuda\d+\.zip$"),
          ("CPU only", "rugnux-{v}-win64-cpu.zip", r"^rugnux-.*-win64-cpu\.zip$")]),
    ],
    "viewer": [
        ("Linux",
         "x86-64 with AVX2, any distribution from RHEL 8 on; a portable archive with the program, "
         "its desktop entry and icon. For the GPU: an NVIDIA driver, 525.60 or newer.",
         [("GPU, CUDA 12", "jfjoch_viewer-{v}-linux-cuda12.tgz", r"^jfjoch_viewer-.*-linux-cuda\d+\.tgz$"),
          ("CPU only", "jfjoch_viewer-{v}-linux-cpu.tgz", r"^jfjoch_viewer-.*-linux-cpu\.tgz$")]),
        ("macOS",
         "Apple Silicon (M1 or newer), macOS 13 Ventura or newer. Signed and notarized disk image; "
         "drag the app to Applications. Intel Macs are not supported.",
         [("Apple Silicon", "jfjoch-viewer-{v}-macos-arm64.dmg", r"^jfjoch-viewer-.*-macos-arm64\.dmg$")]),
        ("Windows",
         "64-bit Windows with AVX (built and verified on Windows 11). An installer with the Qt "
         "runtime included. For the GPU: an NVIDIA R580 driver or newer; no CUDA toolkit.",
         [("GPU, CUDA 13", "jfjoch-viewer-{v}-win64-cuda13.exe", r"^jfjoch-viewer-.*-win64-cuda\d+\.exe$"),
          ("CPU only", "jfjoch-viewer-{v}-win64-cpu.exe", r"^jfjoch-viewer-.*-win64-cpu\.exe$")]),
    ],
}


def _escape(text):
    return text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;").replace('"', "&quot;")


def render(program, version):
    out = ['<div class="jfj-dl" data-program="%s">' % program,
           '<p class="jfj-dl__release">Version <strong data-jfj="version">%s</strong>'
           ' &middot; <a data-jfj="release-url" href="%s/tag/%s">release notes</a>'
           ' &middot; <a href="%s">all releases</a></p>' % (version, RELEASES, version, RELEASES),
           '<div class="jfj-dl__grid">']
    for platform, requirements, archives in PROGRAMS[program]:
        out.append('<div class="jfj-dl__card" data-platform="%s"><h3 class="jfj-dl__platform">%s</h3>'
                   % (platform.lower(), platform))
        for i, (label, pattern, regex) in enumerate(archives):
            name = pattern.format(v=version)
            cls = "jfj-dl__btn" if i == 0 else "jfj-dl__btn jfj-dl__btn--secondary"
            out.append('<a class="%s" href="%s/download/%s/%s" data-match="%s">%s'
                       '<span class="jfj-dl__file">%s</span></a>'
                       % (cls, RELEASES, version, name, _escape(regex), label, name))
        out.append('<p class="jfj-dl__req">%s</p></div>' % requirements)
    out.append('</div><p class="jfj-dl__note" data-jfj="note"></p></div>')
    return "\n".join(out)


class JfjochDownloads(Directive):
    required_arguments = 1

    def run(self):
        program = self.arguments[0]
        if program not in PROGRAMS:
            raise self.error("jfjoch-downloads: unknown program %r (one of %s)"
                             % (program, ", ".join(sorted(PROGRAMS))))
        version = self.state.document.settings.env.config.release
        return [nodes.raw("", render(program, version), format="html")]


def write_landing(app, exception):
    """Render docs/landing/index.html into the HTML output root, next to the Sphinx pages."""
    if exception is not None or app.builder.name != "html":
        return
    src = pathlib.Path(app.confdir) / "landing"
    out = pathlib.Path(app.outdir)
    version = app.config.release
    html = (src / "index.html").read_text(encoding="utf-8")
    html = (html.replace("{{release}}", version)
                .replace("{{downloads:rugnux}}", render("rugnux", version))
                .replace("{{downloads:viewer}}", render("viewer", version)))
    (out / "index.html").write_text(html, encoding="utf-8")
    for name in LANDING_FILES:
        shutil.copy(src / name, out / name)


def setup(app):
    app.add_directive("jfjoch-downloads", JfjochDownloads)
    app.connect("build-finished", write_landing)
    return {"parallel_read_safe": True, "parallel_write_safe": True}

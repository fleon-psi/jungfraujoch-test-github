// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

// Download pages: check the buttons against the release the documentation was built for.
//
// The page is rendered with links for that version (docs/_ext/jfjoch_downloads.py). Once the page
// is up this asks the Gitea API (anonymous, CORS-enabled) for the release tagged with exactly that
// version - never the newest one, so later releases do not move the links - and rewrites each
// button from its asset list: the matching asset's URL and size, or "not part of this release"
// where the platform has none. Without network access, or if the API answers anything but 200
// (the release is not published yet), the built-in links stand.
(function main() {
    // Sphinx puts html_js_files into <head>, before the page's body exists.
    if (document.readyState === "loading") {
        document.addEventListener("DOMContentLoaded", main);
        return;
    }
    var blocks = document.querySelectorAll(".jfj-dl");
    var versionElement = blocks.length ? blocks[0].querySelector("[data-jfj=version]") : null;
    if (!versionElement || !window.fetch) return;
    var version = versionElement.textContent;
    var API = "https://gitea.psi.ch/api/v1/repos/mx/jungfraujoch/releases/tags/" + encodeURIComponent(version);

    function megabytes(bytes) {
        return (bytes / 1048576).toFixed(bytes < 10485760 ? 1 : 0) + " MB";
    }

    function apply(release) {
        var date = release.published_at ? release.published_at.slice(0, 10) : "";
        blocks.forEach(function (block) {
            block.querySelectorAll("[data-jfj=version]").forEach(function (e) { e.textContent = release.tag_name; });
            block.querySelectorAll("[data-jfj=release-url]").forEach(function (e) { e.href = release.html_url; });
            block.querySelectorAll("a[data-match]").forEach(function (a) {
                var re = new RegExp(a.getAttribute("data-match"));
                var asset = release.assets.filter(function (x) { return re.test(x.name); })[0];
                var file = a.querySelector(".jfj-dl__file");
                if (asset) {
                    a.href = asset.browser_download_url;
                    a.classList.remove("jfj-dl__btn--missing");
                    if (file) file.textContent = asset.name + " · " + megabytes(asset.size);
                } else {
                    a.removeAttribute("href");
                    a.classList.add("jfj-dl__btn--missing");
                    if (file) file.textContent = "not part of release " + release.tag_name;
                }
            });
            var note = block.querySelector("[data-jfj=note]");
            if (note) note.textContent = "Links checked against the release page: release " +
                release.tag_name + (date ? ", published " + date : "") + ".";
        });
    }

    fetch(API)
        .then(function (r) { return r.ok ? r.json() : Promise.reject(r.status); })
        .then(function (release) {
            if (!release.draft && release.assets) apply(release);
        })
        .catch(function () { /* offline or API unavailable: the built-in links stand */ });
})();

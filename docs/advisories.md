# Dependency advisory review

**17 December 2026 · Windows x64 · AeroLab 0.1.0**

The compatibility runs used CPython 3.15.2 for development, the clean
dashboard, the build and the numerical wheel, and CPython 3.11.9 for a
second clean application install. The wheel requires only NumPy. None
of the distributions bundles an interpreter, installer or dashboard
framework. These findings describe specific versions and workflows.

## Interpreter and installer

Use a current vendor-patched interpreter before installing over the
network. For new Windows installations, prefer [CPython 3.15.3](https://www.python.org/downloads/release/python-3153/)
or a newer patched release in that series, and current pip. Python 3.11
remains the compatibility floor. Check vendor backports on older branches.
The two compatibility runs predate this guidance.

| Finding and scope | Evidence and disposition |
| --- | --- |
| TLS trust during online installation | [CVE-2026-115557](https://raw.githubusercontent.com/CVEProject/cvelistV5/main/cves/2026/115xxx/CVE-2026-115557.json) covers compromised CA keys. The protections start at 3.11.18, 3.12.16, 3.13.18, 3.14.10 and 3.15.2 in the supported stable lines. **Already fixed** on 3.15.2. **Documented limitation** on the compatibility-only 3.11.9 interpreter. [3.11.18](https://www.python.org/downloads/release/python-31118/) is a source-only security release. |
| pip's bundled CA set | [CVE-2026-133949](https://raw.githubusercontent.com/CVEProject/cvelistV5/main/cves/2026/133xxx/CVE-2026-133949.json) affects pip before 26.2.2 without interpreter protection. The 3.11.9 test environment originally used pip 24.0, local wheels and a disabled network index. **Fixed** in that environment using the local [pip 26.2.2 wheel](https://pypi.org/project/pip/26.2.2/#files) after verifying its SHA-256. The 3.15.2 environments already used pip 26.2.2. Update Python first on older online systems. |
| Windows tar extraction and cookie handling | [3.15.3 security changes](https://docs.python.org/3.15/whatsnew/changelog.html#python-3-15-3-final) fix drive-relative tar members (CVE-2026-107784) and separators in cookie attributes (CVE-2026-16052). Both tested interpreters predate those fixes. **Documented limitations** for hosts. The builder checks every name, type and payload in its own sdist before extraction. The app accepts no archive uploads and sets no user-provided cookie attributes. The framework handles cookies. |
| Bundled XML and compression libraries | The same [CPython changelog](https://docs.python.org/3.15/whatsnew/changelog.html#python-3-15-3-final) lists Expat 2.11.0 and Windows zstd 1.6.0 security updates. Locally, 3.15.2 reports Expat 2.9.0 and zstd 1.5.7. The 3.11.9 environment reports Expat 2.6.0. **Documented limitation** of these interpreters. AeroLab has no untrusted XML or zstd ingestion workflow. No per-library exploitability assessment was made. |
| pip tar fallback | [GHSA-4xh5-x5gv-qwph](https://github.com/advisories/GHSA-4xh5-x5gv-qwph) covers pip through 25.2 on interpreters lacking PEP 706 support, fixed in 25.3. **Not applicable** to the earlier pip 24.0 run. Python 3.11.9 has the filter API, available from 3.11.4 in this series. The Windows filter issue above is separate. |

## Dashboard origins

The primary and both clean application environments used **Streamlit
1.67.0**. The Windows [credential exposure advisory](https://github.com/streamlit/streamlit/security/advisories/GHSA-7p48-42j8-8846)
applies below 1.54.0. **Already fixed** in the tested version and throughout
the declared dashboard range.

**Documented availability limitation.** [Streamlit PR #17923](https://github.com/streamlit/streamlit/pull/17923)
is the same change listed in the [1.68.0 release notes](https://docs.streamlit.io/develop/quick-reference/release-notes)
and [release record](https://github.com/streamlit/streamlit/releases/tag/1.68.0).
A synchronous external-IP lookup could stall the server during cross-origin
WebSocket checks when a host had no outbound access. The fix caches failed
lookups and checks configured origins earlier. Upstream gives no complete
affected-version range or evidence of an access-control bypass for this change.

With the project's [local settings](../.streamlit/config.toml), a focused
check of the installed 1.67.0 origin function simulated failed outbound
lookups. The documented same-origin URL was accepted with zero external
attempts. An unlisted origin was rejected twice, with two simulated HTTP
attempts per check. Each requested a one-second timeout. This measured call
counts only. Even a loopback service can receive cross-origin requests.
CORS, XSRF and host checks remain enabled.

Use the direct local URL. Prefer 1.68.0 or later within the declared 1.x
range for offline hosts. The documented same-origin workflow works on
1.67.0, so the compatibility floor remains unchanged. Only 1.67.0 was
available for local application testing. The fix can still permit an
initial lookup. Disabling usage statistics does not isolate the network.

## Build tooling

**Fixed.** The original 3.11 environment seeded setuptools 65.5.0, below
both fixes for [package URL handling](https://github.com/advisories/GHSA-cx63-2mw6-8hw5)
(affected below 70.0.0) and [PackageIndex downloads](https://github.com/advisories/GHSA-5rjg-fvgr-3xxf)
(affected below 78.1.1). The [build declaration](../pyproject.toml)
requires setuptools >=78.1.1. The final sdist and wheel builder, development
environment and updated 3.11 test environment used 84.2.1. The backend
builds reviewed source locally. It is absent from runtime requirements.

## Selected published advisories

These installed releases fall outside the affected ranges in the linked
records, or include the stated fix.

| Installed version | Finding checked |
| --- | --- |
| NumPy 2.5.5 and pandas 3.1.1 | [NumPy](https://github.com/advisories/GHSA-9fq2-x9r6-wfmf) and [pandas](https://osv.dev/vulnerability/PYSEC-2020-73) deserialization records concern older versions. Never load untrusted pickles. |
| Pillow 13.0.0 | Fixes [TIFF write](https://github.com/advisories/GHSA-xcvg-w56q-r89m) and [FlashPix decode](https://github.com/advisories/GHSA-5x8w-8jj5-q52h) issues. The app generates its own PNGs. |
| PyArrow 26.0.1 | [Apache's 3 November release](https://arrow.apache.org/blog/2026/11/03/26.0.1-release/) updated bundled Brotli for CVE-2026-111497. |
| Starlette 1.10.0 and python-multipart 0.0.34 | [Form limits](https://github.com/advisories/GHSA-82w8-qh3p-5jfq) and [part headers](https://github.com/advisories/GHSA-pp6c-gr5w-3c5g) fixed in 1.3.1 and 0.0.27 respectively. |
| Uvicorn 0.55.0, h11 0.16.0 and websockets 17.4 | [HTTP responses](https://github.com/advisories/GHSA-f97h-2pfx-f59f), [chunk handling](https://github.com/advisories/GHSA-vqfr-h8mv-ghfj) and [fragment memory use](https://github.com/python-websockets/websockets/security/advisories/GHSA-6m5v-9gmr-5665). |
| urllib3 2.8.0 and Jinja2 3.1.6 | Include fixes for [response buffering](https://github.com/advisories/GHSA-vxq7-64xx-v4gw) and [sandbox escape](https://github.com/advisories/GHSA-cpwx-vrp4-4pq7). |

## Inventory coverage and limits

The initial review of the 49 third-party distributions in the primary
environment found 35 empty release-specific [PyPI advisory lists](https://docs.pypi.org/api/json/).
Fourteen responses were truncated. Six had separate upstream checks,
including [Matplotlib 3.11.2](https://github.com/matplotlib/matplotlib/security/advisories).
The follow-up below covers the other eight, the two different 3.11
application versions and the builder's YAML tool. Direct PyPI socket
access from the local process was denied (WinError 10013). Where the
web reader truncated JSON, the review used upstream advisories and
GitHub's reviewed pip records. An empty listing leaves unreported issues
**unassessed**.

| Component and scope | Follow-up and disposition |
| --- | --- |
| charset-normalizer 3.5.3, dashboard HTTP dependencies | [Maintainer advisories](https://github.com/jawah/charset_normalizer/security/advisories) and [pip records](https://github.com/advisories?query=ecosystem%3Apip+affects%3Acharset-normalizer) listed no matching entry. **Limited coverage.** |
| contourpy 1.4.0 (3.15) and 1.3.3 (3.11), plotting | [Maintainer advisories](https://github.com/contourpy/contourpy/security/advisories) and [pip records](https://github.com/advisories?query=ecosystem%3Apip+affects%3Acontourpy) listed no matching entry. **Limited coverage.** |
| fonttools 4.69.1, plotting | [CVE-2023-45139](https://github.com/advisories/GHSA-6673-4983-2vx5) affects 4.28.2 to before 4.43.0. [CVE-2025-66034](https://github.com/advisories/GHSA-768j-98cg-p3fv) affects 4.33.0 to before 4.60.2. **Already fixed** in 4.69.1. |
| kiwisolver 1.5.1, plotting | [Maintainer advisories](https://github.com/nucleic/kiwi/security/advisories) and [pip records](https://github.com/advisories?query=ecosystem%3Apip+affects%3Akiwisolver) listed no matching entry. **Limited coverage.** |
| MarkupSafe 3.0.4, dashboard templating | [Maintainer advisories](https://github.com/pallets/markupsafe/security/advisories) and [pip records](https://github.com/advisories?query=ecosystem%3Apip+affects%3Amarkupsafe) listed no matching entry. **Limited coverage.** |
| rpds-py 2026.9.1, dashboard schema dependencies | [Maintainer advisories](https://github.com/crate-py/rpds/security/advisories) and [pip records](https://github.com/advisories?query=ecosystem%3Apip+affects%3Arpds-py) listed no matching entry. **Limited coverage.** |
| Ruff 0.17.6, development only | The [release-specific advisory list](https://pypi.org/pypi/ruff/0.17.6/json) was recovered and empty. [Maintainer advisories](https://github.com/astral-sh/ruff/security/advisories) listed none. **Limited coverage.** |
| watchdog 7.1.1, dashboard dependency | [Maintainer advisories](https://github.com/gorakhargosh/watchdog/security/advisories) and [pip records](https://github.com/advisories?query=ecosystem%3Apip+affects%3Awatchdog) listed no matching entry. File watching is disabled. **Limited coverage.** |
| NumPy 2.4.6, 3.11 numerical runtime | **Outside the affected ranges** of eight [reviewed records](https://github.com/advisories?query=ecosystem%3Apip+affects%3Anumpy), including the [pre-1.22 finding](https://github.com/advisories/GHSA-fpfv-jqm9-f5jm). This also covers 2.5.5 in the 3.15 environments. |
| PyYAML 6.0.4, workflow inspection only | **Already fixed** for the four [reviewed records](https://github.com/advisories?query=ecosystem%3Apip+affects%3Apyyaml), with fixes through [5.4](https://osv.dev/vulnerability/PYSEC-2021-142). Neither a backend requirement nor a runtime dependency. |

These checks cover the stated releases and records as of the review date.
They do not certify the dependency ranges, future resolutions, bundled
native libraries or browser assets. Recheck the resolved versions when
preparing an installation.

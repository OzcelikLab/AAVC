"""Export one reference release without capturing other files in the store."""

import json
from pathlib import Path
from zipfile import ZipFile, ZipInfo

from . import references as ref


def build(output, release=None, *, store=ref.STORE):
    """Stream just the known files into a ZIP64 archive. Refuse to replace old bundles."""
    output = Path(output).expanduser().resolve()
    ref.require(output.suffix.lower() == ".zip", "Choose a .zip output file")
    ref.require(not output.is_relative_to(store.resolve()), "Write outside references/")
    ref.require(not output.exists(), f"Output already exists: {output}")
    version = ref.release_id(release, store)
    folder = ref.release_directory(version, store)
    doc = ref.manifest(version, store=store)
    ref.connect(version, store=store).close()
    base = f"references/{folder.name}/"
    pointer = (version + "\n").encode("ascii")
    output.parent.mkdir(parents=True, exist_ok=True)
    # Exclusive creation avoids clobbering an earlier archive even in a concurrent export.
    with output.open("xb") as stream:
        try:
            with ZipFile(stream, "w", allowZip64=True) as archive:
                # ZipInfo keeps timestamps fixed across exports of the same release.
                archive.writestr(ZipInfo("references/CURRENT"), pointer)
                if folder.name != version:
                    archive.writestr(ZipInfo(base + ref.ID_FILE), pointer)
                manifest = json.dumps(doc, ensure_ascii=False, indent=2) + "\n"
                archive.writestr(ZipInfo(base + "manifest.json"), manifest)
                for fn in ref.FILES:
                    print(f"Bundling and hashing {fn}", flush=True)
                    with archive.open(base + fn, "w", force_zip64=True) as dest:
                        actual = ref.checksum(folder / fn, dest)
                    ref.require(
                        actual == doc["files"][fn]["sha256"], f"SHA-256 mismatch for {fn}"
                    )
            stream.flush()
            with ZipFile(output) as archive:
                ref.require(archive.testzip() is None, "Archive failed CRC verification")
        except BaseException:
            output.unlink(missing_ok=True)
            raise
    return version

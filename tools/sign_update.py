"""Sign a release EXE update manifest.

The private Ed25519 seed comes only from the AVW_UPDATE_SIGNING_KEY_B64
environment variable (a GitHub Actions secret in release builds).  It is
never read from, or written to, the repository.
"""
import argparse
import base64
import hashlib
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import updater
import version


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("exe")
    ap.add_argument("--version", default=version.VERSION)
    ap.add_argument("--out", default=updater.MANIFEST_NAME)
    args = ap.parse_args()
    encoded = os.environ.get("AVW_UPDATE_SIGNING_KEY_B64", "").strip()
    if not encoded:
        raise SystemExit("AVW_UPDATE_SIGNING_KEY_B64 is not set; refusing to publish an unsigned update")
    try:
        seed = base64.b64decode(encoded, validate=True)
    except Exception:
        raise SystemExit("AVW_UPDATE_SIGNING_KEY_B64 is not valid base64")
    if len(seed) != 32:
        raise SystemExit("AVW_UPDATE_SIGNING_KEY_B64 must decode to a 32-byte Ed25519 seed")
    if updater.ed25519_public_key(seed) != base64.b64decode(updater.UPDATE_PUBLIC_KEY_B64):
        raise SystemExit("Signing key does not match the public key embedded in the app; refusing to sign")
    digest = hashlib.sha256()
    size = 0
    with open(args.exe, "rb") as f:
        while True:
            chunk = f.read(1024 * 1024)
            if not chunk:
                break
            size += len(chunk)
            digest.update(chunk)
    payload = {
        "schema": 1,
        "repo": version.REPO,
        "version": str(args.version).lstrip("vV"),
        "asset_name": updater.EXE_NAME,
        "size": size,
        "sha256": digest.hexdigest(),
    }
    manifest = updater.sign_manifest(payload, seed)
    # Verify our own output before publishing it.
    updater.verify_manifest(manifest)
    with open(args.out, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2, sort_keys=True)
        f.write("\n")
    print("Signed update manifest written to %s" % args.out)


if __name__ == "__main__":
    main()

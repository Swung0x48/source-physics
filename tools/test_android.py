"""Build and run IVP's native matrix, time, geometry and legacy CTest cases on Android."""
import argparse
import json
from pathlib import Path
import re
import shlex
import subprocess
import uuid


TARGETS = ("ivp_matrix_copy_test", "ivp_matrix_precision_test",
           "ivp_time_precision_test", "ivp_legacy_defects_test", "ivp_pointsoup_test")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path, help="Android NDK build with IVP_BUILD_TESTS=ON")
    parser.add_argument("--adb", default="adb")
    parser.add_argument("--serial", required=True)
    args = parser.parse_args()
    build = args.build.resolve()
    subprocess.run(["cmake", "--build", build, "--target", *TARGETS], check=True)
    data = subprocess.check_output(["ctest", "--test-dir", build, "--show-only=json-v1",
                                    "-R", "^ivp_(matrix_copy|matrix_precision|time_precision|legacy_.*|pointsoup_backend)$"])
    tests = json.loads(data)["tests"]
    binaries = {}
    for test in tests:
        exe, *params = test["command"]
        path = Path(exe).resolve()
        if build not in path.parents or path.name not in TARGETS or not path.is_file():
            raise ValueError(f"Unexpected executable for {test['name']}: {path}")
        if not all(re.fullmatch(r"\w+", p) for p in params):
            raise ValueError(f"Unexpected arguments for {test['name']}")
        binaries[path.name] = path
    if set(binaries) != set(TARGETS):
        raise ValueError("Missing IVP tests in the Android build")

    def adb(*command, timeout=30, quiet=False):
        # Degenerate hull tests intentionally produce verbose Qhull diagnostics.
        try:
            subprocess.run([args.adb, "-s", args.serial, *command], check=True, timeout=timeout,
                           capture_output=quiet)
        except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as error:
            if quiet:
                print(((error.stdout or b"") + (error.stderr or b"")).decode(errors="replace"))
            raise

    folder = "/data/local/tmp/ivp-" + uuid.uuid4().hex
    adb("shell", "mkdir", folder)
    try:
        for name, path in binaries.items():
            adb("push", path, folder + "/" + name)
            adb("shell", "chmod", "700", folder + "/" + name)
        for test in tests:
            exe, *params = test["command"]
            print(test["name"], flush=True)
            command = shlex.join([folder + "/" + Path(exe).name, *params])
            timeout = next((p["value"] for p in test["properties"] if p["name"] == "TIMEOUT"), 30)
            adb("shell", command, timeout=timeout, quiet=test["name"] == "ivp_pointsoup_backend")
    finally:
        adb("shell", "rm", "-f", *(folder + "/" + name for name in binaries))
        adb("shell", "rmdir", folder)
    print(f"{len(tests)} Android tests passed")


if __name__ == "__main__":
    main()

import os
import stat
import subprocess
import sys

os.environ.setdefault("M2A_SKIP_GLOBAL_WRAPPERS", "1")
import tempfile
import unittest
from pathlib import Path

from common import environment
from common.installer import (
    ROOT_DEFAULT_636_REF,
    SetupOptions,
    build_brufit_cmake_command,
    build_root_cmake_command,
    create_dep_symlink,
    resolve_latest_v636_ref,
    run_doctor,
    run_setup,
    select_latest_v636_tag,
    validate_brufit_installation,
    validate_moments_installation,
    validate_root_installation,
    write_dot_env,
)


def _make_fake_root(
    prefix: Path,
    version: str = "6.36.08",
    features: str = "mathmore roofit pyroot",
    avx2: bool = True,
    minuit2_lib: bool = True,
) -> Path:
    (prefix / "bin").mkdir(parents=True, exist_ok=True)
    (prefix / "lib").mkdir(parents=True, exist_ok=True)
    (prefix / "include").mkdir(parents=True, exist_ok=True)
    (prefix / "bin" / "thisroot.sh").write_text("#!/bin/bash\n", encoding="utf-8")
    root_bin = prefix / "bin" / "root"
    root_bin.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    os.chmod(root_bin, 0o755)
    root_cfg = prefix / "bin" / "root-config"
    root_cfg.write_text(
        "#!/bin/sh\n"
        'if [ "$1" = "--version" ]; then echo "' + version + '"; fi\n'
        'if [ "$1" = "--features" ]; then echo "' + features + '"; fi\n',
        encoding="utf-8",
    )
    os.chmod(root_cfg, 0o755)
    if minuit2_lib:
        (prefix / "lib" / "libMinuit2.so").write_bytes(b"ELF")
    if avx2:
        (prefix / "lib" / "libRooBatchCompute_AVX2.so").write_bytes(b"ELF")
    return prefix


def _make_fake_brufit(prefix: Path, compiled: bool = True) -> Path:
    (prefix / "macros").mkdir(parents=True, exist_ok=True)
    (prefix / "macros" / "LoadBru.C").write_text("void LoadBru() {}\n", encoding="utf-8")
    (prefix / "CMakeLists.txt").write_text("project(brufit)\n", encoding="utf-8")
    if compiled:
        (prefix / "install" / "lib").mkdir(parents=True, exist_ok=True)
        (prefix / "install" / "lib" / "libbrufit.so").write_bytes(b"ELF")
        (prefix / "install" / "lib" / "libbrufit_rdict.pcm").write_bytes(b"PCM")
    return prefix


def _make_fake_moments(prefix: Path) -> Path:
    (prefix / "cpp").mkdir(parents=True, exist_ok=True)
    (prefix / "moments").mkdir(parents=True, exist_ok=True)
    (prefix / "cpp" / "basisFunctions.C").write_text("// basis\n", encoding="utf-8")
    return prefix


class TestInstaller(unittest.TestCase):
    def test_select_latest_v636_tag(self):
        tags = [
            "refs/tags/v6-34-04",
            "refs/tags/v6-36-00",
            "refs/tags/v6-36-02",
            "refs/tags/v6-36-12",
            "refs/tags/v6-36-14",
            "refs/tags/v6-36-16-rc1",
            "refs/tags/v6-36-08",
            "refs/tags/v6-38-00",
        ]
        self.assertEqual(select_latest_v636_tag(tags), "v6-36-14")
        self.assertIsNone(select_latest_v636_tag(["v6-34-00", "v6-36-00-rc1"]))
        self.assertEqual(resolve_latest_v636_ref("/nonexistent/repo"), ROOT_DEFAULT_636_REF)
        self.assertEqual(ROOT_DEFAULT_636_REF, "v6-36-14")

    def test_build_root_and_brufit_cmake_commands(self):
        src = Path("/tmp/root_src")
        obj = Path("/tmp/root_obj")
        inst = Path("/tmp/root_inst")
        cmd = build_root_cmake_command(
            source_dir=src,
            build_dir=obj,
            install_dir=inst,
            python_exe="/tmp/pixi/bin/python",
            simd="avx2",
            cuda=False,
            cc="/usr/bin/cc",
            cxx="/usr/bin/c++",
        )
        self.assertIn("-DCMAKE_BUILD_TYPE=Release", cmd)
        self.assertIn("-DCMAKE_CXX_STANDARD=17", cmd)
        self.assertIn("-Dmathmore=ON", cmd)
        self.assertIn("-Droofit=ON", cmd)
        self.assertIn("-Dpyroot=ON", cmd)
        self.assertIn("-DPython3_EXECUTABLE=/tmp/pixi/bin/python", cmd)
        self.assertIn("-Dveccore=ON", cmd)
        self.assertIn("-Dvc=ON", cmd)
        self.assertIn("-Dbuiltin_veccore=ON", cmd)
        self.assertIn("-Dbuiltin_vc=ON", cmd)
        self.assertIn("-DCMAKE_CXX_FLAGS=-mavx2", cmd)
        self.assertIn("-DCMAKE_C_COMPILER=/usr/bin/cc", cmd)
        self.assertIn("-DCMAKE_CXX_COMPILER=/usr/bin/c++", cmd)
        self.assertNotIn("-Dcuda=ON", cmd)

        cmd_native = build_root_cmake_command(
            src, obj, inst, "/tmp/python", simd="native", cuda=True, cc="/usr/bin/cc", cxx="/usr/bin/c++"
        )
        self.assertIn("-DCMAKE_CXX_FLAGS=-march=native", cmd_native)
        self.assertIn("-Dcuda=ON", cmd_native)

        bf_cmd = build_brufit_cmake_command(Path("/tmp/brufit"), simd="native", cc="/usr/bin/cc", cxx="/usr/bin/c++")
        self.assertIn("-DCMAKE_INSTALL_PREFIX=/tmp/brufit/install", bf_cmd)
        self.assertIn("-DCMAKE_CXX_FLAGS=-march=native", bf_cmd)

    def test_validation_helpers(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            good_root = _make_fake_root(tmp / "root_good")
            res = validate_root_installation(good_root)
            self.assertTrue(res.ok, res.errors)
            self.assertEqual(res.details["version"], "6.36.08")
            self.assertEqual(res.details["avx2_batch"], "yes")

            bad_root = _make_fake_root(tmp / "root_no_mathmore", features="minuit2 roofit pyroot")
            res_bad = validate_root_installation(bad_root)
            self.assertFalse(res_bad.ok)
            self.assertTrue(any("mathmore" in e for e in res_bad.errors))

            no_minuit2 = _make_fake_root(tmp / "root_no_minuit2", features="mathmore roofit pyroot", minuit2_lib=False)
            res_no_m2 = validate_root_installation(no_minuit2)
            self.assertFalse(res_no_m2.ok)
            self.assertTrue(any("Minuit2" in e for e in res_no_m2.errors))

            good_bf = _make_fake_brufit(tmp / "brufit_good", compiled=True)
            self.assertTrue(validate_brufit_installation(good_bf).ok)

            unbuilt_bf = _make_fake_brufit(tmp / "brufit_src", compiled=False)
            res_unbuilt = validate_brufit_installation(unbuilt_bf)
            self.assertFalse(res_unbuilt.ok)
            self.assertEqual(res_unbuilt.details.get("needs_build"), "yes")

            good_mom = _make_fake_moments(tmp / "Moments")
            self.assertTrue(validate_moments_installation(good_mom).ok)
            self.assertFalse(validate_moments_installation(tmp / "missing_moments").ok)

    def test_symlinks_dot_env_and_resolution(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            repo = tmp / "repo"
            repo.mkdir()
            root_dir = _make_fake_root(tmp / "external_root_636")
            bf_dir = _make_fake_brufit(tmp / "external_brufit")
            mom_dir = _make_fake_moments(tmp / "external_moments")

            l_root = create_dep_symlink("root", root_dir, repo_root=repo)
            l_bf = create_dep_symlink("brufit", bf_dir, repo_root=repo)
            l_mom = create_dep_symlink("moments", mom_dir, repo_root=repo)
            self.assertEqual(l_root.resolve(), root_dir.resolve())
            self.assertEqual(l_bf.resolve(), bf_dir.resolve())
            self.assertEqual(l_mom.resolve(), mom_dir.resolve())

            # Internal relative symlink under .deps/build/
            internal_target = repo / ".deps" / "build" / "root_install"
            _make_fake_root(internal_target)
            l_rel = create_dep_symlink("root", internal_target, repo_root=repo)
            self.assertEqual(Path(os.readlink(l_rel)), Path("build/root_install"))
            self.assertEqual(l_rel.resolve(), internal_target.resolve())

            # Non-empty real directory cannot be clobbered
            real_dir = repo / ".deps" / "real_dir"
            real_dir.mkdir(parents=True)
            (real_dir / "keep.txt").write_text("keep", encoding="utf-8")
            with self.assertRaises(RuntimeError):
                create_dep_symlink("real_dir", root_dir, repo_root=repo)

            # `.env` write + backup on change
            env_path = write_dot_env(str(root_dir), str(bf_dir), str(mom_dir), repo_root=repo)
            content = env_path.read_text(encoding="utf-8")
            self.assertIn(f"ROOTSYS={root_dir}", content)
            self.assertIn(f"BRUFIT={bf_dir}", content)
            self.assertIn(f"MOMENTS_MAIN={mom_dir}", content)

            # Same content does not create backup
            write_dot_env(str(root_dir), str(bf_dir), str(mom_dir), repo_root=repo)
            self.assertEqual(list(repo.glob(".env.bak.*")), [])

            # Modified content backs up previous `.env`
            write_dot_env(str(internal_target), str(bf_dir), str(mom_dir), repo_root=repo)
            self.assertEqual(len(list(repo.glob(".env.bak.*"))), 1)

    def test_clean_build_env_and_deps_fallback(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            repo = tmp / "repo"
            repo.mkdir()
            root_dir = _make_fake_root(tmp / "root_ext")
            bf_dir = _make_fake_brufit(tmp / "brufit_ext")
            mom_dir = _make_fake_moments(tmp / "moments_ext")
            create_dep_symlink("root", root_dir, repo_root=repo)
            create_dep_symlink("brufit", bf_dir, repo_root=repo)
            create_dep_symlink("moments", mom_dir, repo_root=repo)

            orig_env = os.environ.copy()
            try:
                os.environ["MOMS2AMPS"] = str(repo)
                os.environ["CC"] = "/tmp/.pixi/envs/default/bin/x86_64-conda-linux-gnu-cc"
                os.environ["CXX"] = "/tmp/.pixi/envs/default/bin/x86_64-conda-linux-gnu-c++"
                os.environ["AR"] = "x86_64-conda-linux-gnu-ar"
                os.environ["RANLIB"] = "x86_64-conda-linux-gnu-ranlib"
                os.environ["LD"] = "x86_64-conda-linux-gnu-ld"
                os.environ["HOST"] = "x86_64-conda-linux-gnu"
                os.environ["PATH"] = "/tmp/.pixi/envs/default/bin:/usr/bin:/bin"
                os.environ["LD_LIBRARY_PATH"] = "/tmp/.pixi/envs/default/lib:/usr/lib64"
                os.environ.pop("ROOTSYS", None)
                os.environ.pop("BRUFIT", None)
                os.environ.pop("MOMENTS_MAIN", None)
                os.environ.pop("CONDA_BACKUP_ROOTSYS", None)

                self.assertEqual(Path(environment.resolve_rootsys()).resolve(), root_dir.resolve())
                self.assertEqual(Path(environment.resolve_brufit()).resolve(), bf_dir.resolve())
                self.assertEqual(Path(environment.resolve_moments_main()).resolve(), mom_dir.resolve())

                scrubbed = environment.get_clean_system_build_env()
                self.assertNotIn("CC", scrubbed)
                self.assertNotIn("CXX", scrubbed)
                self.assertNotIn("AR", scrubbed)
                self.assertNotIn("RANLIB", scrubbed)
                self.assertNotIn("LD", scrubbed)
                self.assertNotIn("HOST", scrubbed)
                self.assertNotIn(".pixi", scrubbed["PATH"])
                self.assertNotIn(".pixi", scrubbed.get("LD_LIBRARY_PATH", ""))
            finally:
                os.environ.clear()
                os.environ.update(orig_env)

    def test_run_setup_interactive_softlink(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            repo = tmp / "repo"
            repo.mkdir()
            root_dir = _make_fake_root(tmp / "my_root_636")
            bf_dir = _make_fake_brufit(tmp / "my_brufit")
            mom_dir = _make_fake_moments(tmp / "my_moments")

            empty_bin = tmp / "empty_bin"
            empty_bin.mkdir()
            answers = iter([
                str(root_dir),  # ROOT path prompt
                str(bf_dir),    # BruFit path prompt
                str(mom_dir),   # Moments path prompt
                "n",            # Don't run `pixi install -e py39` inside test
            ])
            orig_env = os.environ.copy()
            from unittest import mock
            try:
                os.environ["MOMS2AMPS"] = str(repo)
                os.environ["M2A_SKIP_GLOBAL_WRAPPERS"] = "1"
                os.environ["PATH"] = str(empty_bin)
                for k in ("ROOTSYS", "BRUFIT", "MOMENTS_MAIN", "CONDA_BACKUP_ROOTSYS"):
                    os.environ.pop(k, None)

                opts = SetupOptions(skip_compile=True, skip_doctor=True)
                with mock.patch("common.installer.install_global_cli_wrappers") as mock_wrap:
                    rc = run_setup(opts=opts, input_fn=lambda _: next(answers), repo_root=repo)
                    mock_wrap.assert_not_called()
                self.assertEqual(rc, 0)
                self.assertEqual((repo / ".deps" / "root").resolve(), root_dir.resolve())
                self.assertEqual((repo / ".deps" / "brufit").resolve(), bf_dir.resolve())
                self.assertEqual((repo / ".deps" / "moments").resolve(), mom_dir.resolve())
                self.assertTrue((repo / ".env").is_file())
            finally:
                os.environ.clear()
                os.environ.update(orig_env)

    def test_run_doctor_empty_repo_fails_cleanly_and_cli_help(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            repo = Path(tmpdir) / "empty_repo"
            repo.mkdir()
            orig_env = os.environ.copy()
            try:
                os.environ["MOMS2AMPS"] = str(repo)
                for k in ("ROOTSYS", "BRUFIT", "MOMENTS_MAIN", "CONDA_BACKUP_ROOTSYS"):
                    os.environ.pop(k, None)
                rc = run_doctor(repo_root=repo)
                self.assertEqual(rc, 1)
            finally:
                os.environ.clear()
                os.environ.update(orig_env)

        repo_root = Path(__file__).resolve().parent.parent
        env = dict(os.environ, PYTHONPATH=str(repo_root / "python"))
        for subcmd in ("setup", "doctor", "uninstall"):
            proc = subprocess.run(
                [sys.executable, "-m", "common.installer", subcmd, "--help"],
                env=env,
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)

    def test_install_and_uninstall_global_cli_wrappers(self):
        from common.installer import install_global_cli_wrappers, run_uninstall

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            repo = tmp_path / "repo"
            (repo / ".deps").mkdir(parents=True)
            (repo / ".env").write_text("ROOTSYS=/tmp/root\n", encoding="utf-8")
            bin_dir = tmp_path / "bin"
            installed = install_global_cli_wrappers(repo_root=repo, bin_dir=bin_dir)
            self.assertEqual([p.name for p in installed], ["momentfit", "mom2amp"])
            for p, mod in zip(installed, ("momentfit.cli", "mom2amp.cli")):
                self.assertTrue(p.is_file())
                self.assertTrue(os.access(p, os.X_OK))
                txt = p.read_text(encoding="utf-8")
                self.assertIn(f'M2A_ROOT="{repo.resolve()}"', txt)
                self.assertIn(f"-m {mod}", txt)

            rc = run_uninstall(repo_root=repo, bin_dir=bin_dir, remove_env=True, yes=True)
            self.assertEqual(rc, 0)
            for p in installed:
                self.assertFalse(p.exists())
            self.assertFalse((repo / ".env").exists())


if __name__ == "__main__":
    unittest.main()

"""Build the pinned Windows Qt shim with a targeted Qt 6.12 compatibility fix."""

from pathlib import Path
import subprocess
import sys


def write_if_changed(path, data):
    if not path.exists() or path.read_bytes() != data:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)


def main():
    qt_fortran = Path(sys.argv[1]).resolve()
    # Leave fpm's fetched checkout intact. Keeping this copy in the current
    # Pixi environment lets upstream's DLL builder reuse its mtime cache.
    work = Path.cwd() / "build" / "qtf" / "qt-fortran-0.1.0-compat"
    shim = qt_fortran / "src" / "shim"
    gui_path = shim / "qtf_gui.cpp"
    gui = gui_path.read_bytes().replace(b"\r\n", b"\n")
    before = (
        b"    const QPoint p(qRound(x), qRound(y));\n"
        b"    switch (type) {\n"
        b"    case QEvent::DragEnter:"
    )
    after = (
        b"#if QT_VERSION >= QT_VERSION_CHECK(6, 12, 0)\n"
        b"    const QPointF p(qRound(x), qRound(y));\n"
        b"#else\n"
        b"    const QPoint p(qRound(x), qRound(y));\n"
        b"#endif\n"
        b"    switch (type) {\n"
        b"    case QEvent::DragEnter:"
    )
    if gui.count(before) != 1:
        sys.exit("Unexpected Qt shim source. Review or remove the Qt 6.12 compatibility fix.")
    for source in sorted(shim.iterdir()):
        if source.suffix in {".cpp", ".h"}:
            data = gui.replace(before, after) if source == gui_path else source.read_bytes()
            write_if_changed(work / source.relative_to(qt_fortran), data)
    tool = Path("tools") / "fpm_qt.py"
    write_if_changed(work / tool, (qt_fortran / tool).read_bytes())
    return subprocess.call([sys.executable, str(work / tool), *sys.argv[2:]])


if __name__ == "__main__":
    sys.exit(main())

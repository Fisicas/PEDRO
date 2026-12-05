"""Give the PEDRO window its own identity when Python hosts multiple apps."""

from pathlib import Path
import sys
import warnings

from PySide6.QtGui import QIcon


APP_USER_MODEL_ID = "Fisicas.PEDRO"
ASSETS = Path(__file__).resolve().parent / "assets"


def set_process_identity():
    """Set Windows taskbar grouping before creating the QApplication."""
    if sys.platform != "win32":
        return

    from ctypes import WinDLL
    from ctypes.wintypes import LONG, LPCWSTR

    set_app_id = WinDLL("shell32").SetCurrentProcessExplicitAppUserModelID
    set_app_id.argtypes = (LPCWSTR,)
    set_app_id.restype = LONG
    result = set_app_id(APP_USER_MODEL_ID)
    if result < 0:
        warnings.warn(f"Could not set the PEDRO taskbar identity (HRESULT 0x{result & 0xffffffff:08x})",
                      RuntimeWarning, stacklevel=2)


def app_icon():
    """Load the multi-resolution Windows resource or the portable PEDRO logo."""
    if sys.platform == "win32":
        icon = QIcon(str(ASSETS / "pedro.ico"))
        if not icon.isNull():
            return icon
    return QIcon(str(ASSETS / "logo.svg"))

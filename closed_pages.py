"""
Delete what visitors have uploaded after they have closed the page.

When a page is closed, Streamlit only stops its session: the uploaded files stay in the memory of the server, and Streamlit does not
know the folders that the app has made. After a short network problem, Streamlit lets the page go on with its session for up to 2
minutes. So this module waits a little less than that, then closes the session for good and deletes its files.
"""
import asyncio
import logging
import threading
import time
from typing import Callable, Dict, Optional

from streamlit import runtime
from streamlit.runtime.scriptrunner import get_script_run_ctx

WAIT = 100          # seconds from the end of the connection. Less than the 2 minutes of Streamlit, which then forgets the session
CHECK = 1           # seconds between two looks at the open pages. A page that comes back for a shorter time is not noticed
DOWNLOADS = 5       # seconds until the second look at the downloads, see _forget_downloads()

_log = logging.getLogger(__name__)
_lock = threading.Lock()
_pages: Dict[str, dict] = {}                    # {session id: {"seen": last time with a connection, "delete": function}}
_watcher: Optional[threading.Thread] = None     # runs only while there are pages


def watch(delete: Callable[[], None]) -> None:
    """Call this in every run of the page. delete: deletes the folders of this page. It is called after the page was closed."""
    global _watcher
    session = get_script_run_ctx()
    if session is None or not runtime.exists():
        return
    with _lock:
        _pages[session.session_id] = {"seen": time.monotonic(), "delete": delete}
        if _watcher is None or not _watcher.is_alive():         # not alive: the server could not start it
            _watcher = threading.Thread(target=_look_after_pages, name="closed_pages", daemon=True)
            try:
                _watcher.start()
            except RuntimeError:                                # the next run of any page tries again
                _log.exception("Could not start to look after the pages")


def _look_after_pages() -> None:
    global _watcher
    downloads = None                    # when to look at the downloads
    while True:
        time.sleep(CHECK)
        if downloads and time.monotonic() > downloads:
            downloads = None
            _forget_downloads()
        with _lock:
            if not runtime.exists():
                _pages.clear()
            if not _pages and not downloads:
                _watcher = None
                return
            pages = dict(_pages)
        for session_id, page in pages.items():
            try:
                if _is_closed(session_id, page):
                    with _lock:
                        _pages.pop(session_id, None)
                    downloads = time.monotonic() + DOWNLOADS
                    page["delete"]()
            except Exception:           # one page must not stop the others
                _log.exception("Could not delete the files of a closed page")


def _is_closed(session_id: str, page: dict) -> bool:
    """Whether the page was closed. If so, its session is closed, too, with the uploaded files that are in the memory of Streamlit."""
    streamlit = runtime.get_instance()
    if streamlit.is_active_session(session_id):
        page["seen"] = time.monotonic()
        return False
    without = time.monotonic() - page["seen"]
    if without < WAIT:
        return False

    async def close() -> bool:
        if streamlit.is_active_session(session_id):         # it has just come back
            return False
        memory = _memory_of(session_id)
        streamlit.close_session(session_id)
        if memory is not None:
            memory.clear()
        return True

    try:
        # Streamlit wants this in its own thread
        closed = asyncio.run_coroutine_threadsafe(close(), streamlit.stopped.get_loop()).result(timeout=30)
    except Exception:
        _log.exception("Could not close a session")
        closed = without > 2 * WAIT                         # by now, Streamlit has forgotten it
    if closed:
        streamlit.uploaded_file_mgr.remove_session_files(session_id)        # already done, unless Streamlit had forgotten the session
    return closed


def _memory_of(session_id: str):
    """
    The st.session_state of a page, with the content of its uploaded files. After the last page was closed, Streamlit would keep it until
    the next visitor comes. Streamlit has no public function for this.
    """
    try:
        return runtime.get_instance()._session_mgr.get_session_info(session_id).session.session_state
    except Exception:
        _log.exception("Could not find the memory of a closed page")
        return None


def _forget_downloads() -> None:
    """Streamlit deletes a file that was downloaded only at the second look after its page was closed. This is the second one."""
    try:
        runtime.get_instance().media_file_mgr.remove_orphaned_files()
    except Exception:
        _log.exception("Could not delete the downloads of a closed page")

import os
import stat
import sys

import pytest

# 让 tests 在任意工作目录下都能 import 工程包
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)


@pytest.fixture(autouse=True)
def _restore_readonly_tmp(tmp_path):
    """归档快照/读段在测试运行期是 0444 只读；拆卸前恢复写位，
    让 pytest 的 tmp_path 清理能正常 unlink，不影响运行期不可涂改断言。"""
    yield
    for dirpath, _dirs, files in os.walk(tmp_path):
        for name in files:
            p = os.path.join(dirpath, name)
            try:
                os.chmod(p, stat.S_IWUSR | stat.S_IRUSR)
            except OSError:
                pass

#!/bin/bash
# snap.sh PID "lệnh python" : xếp lệnh vào Py_AddPendingCall, chạy ở ranh giới bytecode kế tiếp.
gdb -p "$1" -batch -ex "set \$s = (char*)malloc(4000)" -ex "call (char*)strcpy(\$s, \"$2\")" \
  -ex "call (int)Py_AddPendingCall((int(*)(void*))&PyRun_SimpleString, (void*)\$s)" 2>&1 | grep -E '^\$|rror' 

# MAP: delfin/agent/service/supervisor.py at origin/main 94d273f77 (2963 lines)

## Top-level names, line ranges, and which module names each one reads

| lines | kind | name | module names read |
|---|---|---|---|
| 71-71 | Assign | `SERVICE_VERSION` | - |
| 75-75 | Assign | `SERVICE_REQUESTS` | - |
| 79-79 | Assign | `MESSENGER_BRIDGE_CLIENT` | - |
| 82-86 | Assign | `FORWARDED` | - |
| 89-107 | Assign | `ACTING` | - |
| 109-109 | Assign | `UNKNOWN_SESSION` | - |
| 110-110 | Assign | `WORKER_GONE` | - |
| 116-116 | Assign | `CLIENT_BACKLOG_BYTES` | - |
| 117-117 | Assign | `CLIENT_STUCK_S` | - |
| 119-119 | Assign | `CLIENT_BACKLOG_HARD_BYTES` | - |
| 122-122 | Assign | `MAX_CLIENTS` | - |
| 125-125 | Assign | `HELLO_LINE_BYTES` | - |
| 128-128 | Assign | `CREATE_TIMEOUT_S` | - |
| 131-131 | Assign | `SHUTDOWN_GRACE_S` | - |
| 136-136 | Assign | `FORWARD_TIMEOUT_S` | - |
| 140-140 | Assign | `REPLAY_BUDGET_BYTES` | - |
| 146-146 | Assign | `SLEEP_AFTER_S` | - |
| 152-152 | Assign | `UNUSED_GRACE_S` | - |
| 155-155 | Assign | `_KEEP_LINE` | - |
| 159-159 | Assign | `DORMANT_KEEP_S` | - |
| 165-167 | Assign | `RESUME_SETTINGS` | - |
| 171-171 | Assign | `OLD_WORKER_WAIT_S` | - |
| 176-176 | Assign | `ATTENTION_POLL_S` | - |
| 179-179 | Assign | `ATTENTION_FULL_S` | - |
| 184-184 | Assign | `CLUSTER_WATCH_S` | - |
| 187-191 | FunctionDef | `_cluster_watch_every` | `CLUSTER_WATCH_S` |
| 194-220 | FunctionDef | `_on_a_daemon_thread` | - |
| 225-225 | Assign | `ACTIVITY_EVENTS` | - |
| 231-231 | Assign | `HOST_GONE_WAIT_S` | - |
| 235-235 | Assign | `CHAT_SNAPSHOT_MAX` | - |
| 239-239 | Assign | `DASHBOARD_CLIENTS` | - |
| 242-242 | Assign | `LINUX` | - |
| 245-250 | FunctionDef | `_start_ticks` | - |
| 253-255 | FunctionDef | `_process_guard` | - |
| 258-285 | FunctionDef | `_same_process` | `LINUX`, `_process_guard`, `_start_ticks` |
| 288-305 | FunctionDef | `_ppid` | `LINUX` |
| 308-320 | FunctionDef | `_peer_pid` | `LINUX` |
| 323-329 | FunctionDef | `_gist` | - |
| 332-342 | FunctionDef | `_answer_gist` | - |
| 345-358 | FunctionDef | `_tool_gist` | `_gist` |
| 361-373 | FunctionDef | `_asked_gist` | `_gist` |
| 376-380 | FunctionDef | `_cmdline_of` | - |
| 383-406 | FunctionDef | `_a_dashboard_kernel` | `LINUX`, `_a_hidden_dashboard_kernel`, `_cmdline_of`, `_environ_of`, `_ppid`, `_process_guard` |
| 409-435 | FunctionDef | `_a_hidden_dashboard_kernel` | `_process_guard` |
| 438-455 | FunctionDef | `_environ_of` | `LINUX` |
| 458-462 | ClassDef | `WorkerFailed` | - |
| 465-791 | ClassDef | `Session` | `ACTIVITY_EVENTS`, `REPLAY_BUDGET_BYTES`, `RESUME_SETTINGS`, `WORKER_GONE`, `WorkerFailed`, `_answer_gist`, `_asked_gist`, `_gist`, `_tool_gist` |
| 794-804 | ClassDef | `_HostPipe` | - |
| 807-830 | ClassDef | `_HostProc` | `_HostPipe` |
| 833-941 | ClassDef | `HostedSession` | `CHAT_SNAPSHOT_MAX`, `DASHBOARD_CLIENTS`, `Session`, `_HostProc`, `_start_ticks` |
| 944-951 | FunctionDef | `_named` | - |
| 954-982 | FunctionDef | `_elsewhere` | - |
| 985-1050 | ClassDef | `Client` | `CLIENT_BACKLOG_BYTES`, `CLIENT_BACKLOG_HARD_BYTES`, `CLIENT_STUCK_S` |
| 1053-2777 | ClassDef | `Supervisor` | `ACTING`, `ATTENTION_FULL_S`, `ATTENTION_POLL_S`, `CREATE_TIMEOUT_S`, `Client`, `DASHBOARD_CLIENTS`, `DORMANT_KEEP_S`, `FORWARDED`, `FORWARD_TIMEOUT_S`, `HELLO_LINE_BYTES`, `HOST_GONE_WAIT_S`, `HostedSession`, `MAX_CLIENTS`, `MESSENGER_BRIDGE_CLIENT`, `OLD_WORKER_WAIT_S`, `SERVICE_REQUESTS`, `SERVICE_VERSION`, `SHUTDOWN_GRACE_S`, `SLEEP_AFTER_S`, `Session`, `UNKNOWN_SESSION`, `UNUSED_GRACE_S`, `WORKER_GONE`, `WorkerFailed`, `_KEEP_LINE`, `_Refusal`, `_a_dashboard_kernel`, `_alive_service`, `_alive_worker`, `_cluster_watch_every`, `_dormant_replay`, `_elsewhere`, `_environ_of`, `_how_it_died`, `_named`, `_on_a_daemon_thread`, `_peer_pid`, `_ppid`, `_release`, `_same_process`, `_saves`, `_usable_record`, `past_sessions` |
| 2780-2783 | FunctionDef | `_saves` | - |
| 2786-2793 | FunctionDef | `_release` | - |
| 2796-2800 | FunctionDef | `_usable_record` | - |
| 2803-2817 | FunctionDef | `_dormant_replay` | `REPLAY_BUDGET_BYTES` |
| 2820-2834 | FunctionDef | `_cmdline_has` | `LINUX`, `_REGISTERED_KIND`, `_process_guard` |
| 2838-2839 | Assign | `_REGISTERED_KIND` | - |
| 2842-2843 | FunctionDef | `_alive_service` | `_cmdline_has` |
| 2846-2847 | FunctionDef | `_alive_worker` | `_cmdline_has` |
| 2850-2860 | FunctionDef | `_how_it_died` | - |
| 2863-2882 | FunctionDef | `past_sessions` | - |
| 2885-2888 | ClassDef | `_Refusal` | - |
| 2891-2899 | FunctionDef | `parse_args` | - |
| 2902-2959 | FunctionDef | `main` | `SERVICE_VERSION`, `SLEEP_AFTER_S`, `Supervisor`, `_process_guard`, `parse_args` |

## The three classes and the helpers only they use

- `Session` (465-791) reads module names: `ACTIVITY_EVENTS`, `REPLAY_BUDGET_BYTES`, `RESUME_SETTINGS`, `WORKER_GONE`, `WorkerFailed`, `_answer_gist`, `_asked_gist`, `_gist`, `_tool_gist`
- `HostedSession` (833-941) reads module names: `CHAT_SNAPSHOT_MAX`, `DASHBOARD_CLIENTS`, `Session`, `_HostProc`, `_start_ticks`
- `Client` (985-1050) reads module names: `CLIENT_BACKLOG_BYTES`, `CLIENT_BACKLOG_HARD_BYTES`, `CLIENT_STUCK_S`
- `_HostPipe` (794-804) reads module names: (none)
- `_HostProc` (807-830) reads module names: `_HostPipe`
- `_gist` (323-329) reads module names: (none)
- `_answer_gist` (332-342) reads module names: (none)
- `_tool_gist` (345-358) reads module names: `_gist`
- `_asked_gist` (361-373) reads module names: `_gist`
- `_start_ticks` (245-250) reads module names: (none)
- `WorkerFailed` (458-462) reads module names: (none)

## Module names read by the moved classes that are also read outside them

- `DASHBOARD_CLIENTS`: read inside the move group and outside by ['Supervisor']
- `REPLAY_BUDGET_BYTES`: read inside the move group and outside by ['_dormant_replay']
- `Session`: read inside the move group and outside by ['Supervisor']
- `WORKER_GONE`: read inside the move group and outside by ['Supervisor']
- `WorkerFailed`: read inside the move group and outside by ['Supervisor']
- `_start_ticks`: read inside the move group and outside by ['_same_process']

## Tests that patch or read a moved name

```
tests/test_the_agent_service_stops_cleanly_and_tells_windows_the_truth.py:599:    monkeypatch.setattr(supervisor, "CLIENT_STUCK_S", 0.1)
tests/test_the_agent_service_stops_cleanly_and_tells_windows_the_truth.py:600:    monkeypatch.setattr(supervisor, "CLIENT_BACKLOG_BYTES", 100)
```

`patch("delfin.agent.service.supervisor.X")` occurrences:
```
(none)
```

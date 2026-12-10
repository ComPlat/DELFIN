"""A daemon ``errorAgent`` is logged with what it is about.

Input: daemon ``chatError`` events whose error is ``errorAgent`` with a
nested ``agentError`` (a relay that timed out, a queue the relay refused),
and one without the nesting.
Output: the gateway's log line names the agent error's type, the nested
error's type and the relay's host -- on the Raspberry Pi the log said only
"daemon chatError: errorAgent" every few seconds while a phone could not
pair, which told nothing about the cause.
"""
from __future__ import annotations

from delfin.messenger import gateway


def _logged(event, capsys):
    gateway._log_daemon_error(event)
    return capsys.readouterr().err.strip()


def test_a_relay_timeout_names_broker_timeout_and_the_host(capsys):
    event = {'type': 'chatError', 'chatError': {'type': 'errorAgent', 'agentError': {
        'type': 'BROKER', 'brokerAddress': 'smp://AbCdEf0123456789=@smp8.simplex.im',
        'brokerErr': {'type': 'TIMEOUT'}}}}
    line = _logged(event, capsys)
    assert line == '[gateway] daemon chatError: errorAgent BROKER TIMEOUT smp8.simplex.im'
    assert 'AbCdEf0123456789' not in line          # the server key stays out


def test_a_refused_queue_names_smp_auth(capsys):
    event = {'type': 'chatError', 'chatError': {'type': 'errorAgent', 'agentError': {
        'type': 'SMP', 'serverAddress': 'smp://key@smp11.simplex.im:5223',
        'smpErr': {'type': 'AUTH'}}}}
    assert _logged(event, capsys) == '[gateway] daemon chatError: errorAgent SMP AUTH smp11.simplex.im'


def test_an_agent_error_without_nesting_still_logs_its_kind(capsys):
    event = {'type': 'chatError', 'chatError': {'type': 'errorAgent'}}
    assert _logged(event, capsys) == '[gateway] daemon chatError: errorAgent'


def test_other_errors_log_as_before(capsys):
    event = {'type': 'chatError', 'chatError': {'type': 'error', 'errorType': {
        'type': 'groupNotFound', 'message': ''}}}
    assert _logged(event, capsys) == '[gateway] daemon chatError: groupNotFound'

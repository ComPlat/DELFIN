"""The MQTT driver arms a device-side timer in the encoding its topic expects.

A Tasmota ``PulseTime`` command reads 1..111 as 0.1 s units and 112..64900
as seconds + 100 (docs/design/lab-control.md, reference [tasmota]); the
driver published the raw deadline, so ``deadman_s: 30`` armed a 3 s timer.
A ``PulseTime`` topic now gets the encoding the Tasmota HTTP driver already
uses; any other timer topic keeps whole seconds, and never "0" (which a
timer firmware reads as "disarm").

Fake broker only: no network, no paho-mqtt, no device.
"""

from __future__ import annotations

import pytest

from test_drivers_mqtt import FakeBroker, _Clock, _device_doc, _manifest_with, _relay1

from delfin.lab.drivers import mqtt
from delfin.lab.drivers.shelly_tasmota import _pulsetime_value


def _arm(topic, seconds):
    clock = _Clock()
    fake = FakeBroker(clock)
    doc = _device_doc()
    doc["address"]["arm_topic"] = topic
    drv = mqtt.MqttDriver(clock=clock, transport=fake)
    assert drv.arm_watchdog(_relay1(_manifest_with(doc)), seconds) is True
    return [p[1] for p in fake.published if p[0] == topic]


@pytest.mark.parametrize("topic", ["cmnd/heater/PulseTime1",
                                   "cmnd/heater/PulseTime",
                                   "cmnd/heater/pulsetime2", "PulseTime1"])
@pytest.mark.parametrize("seconds,payload", [(30, "130"), (5, "50"),
                                             (11.1, "111"), (0.05, "1")])
def test_a_pulsetime_topic_gets_the_pulsetime_encoding(topic, seconds,
                                                       payload):
    assert _arm(topic, seconds) == [payload]
    assert payload == str(_pulsetime_value(seconds))


def test_any_other_timer_topic_keeps_whole_seconds():
    """Control: the generic timer topic is unchanged."""
    assert _arm("lab/relay1/arm", 30) == ["30"]
    assert _arm("cmnd/heater/PulseTimeout", 30) == ["30"]


def test_a_sub_second_deadline_never_publishes_disarm():
    assert _arm("lab/relay1/arm", 0.5) == ["1"]

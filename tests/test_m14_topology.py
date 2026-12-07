"""A face touch and a flux zero without a sign change are distinct diagnostics."""
from scripts.heatflux_audit.m14 import Topology, ZeroEvents


def test_a_face_touch_does_not_count_as_a_traversal():
    track = Topology(32,0.55)
    track.advance(0.25,0.55,0.5625)
    track.advance(0.26,0.5625,0.55)
    assert track.raw_crossings == [1,1]
    assert track.strict_crossings == [0,0]


def test_zero_contact_is_distinct_from_genuine_reversal():
    events = ZeroEvents()
    for t,q in enumerate([1,0,1,0,-1,0,1]):
        events.observe(t,q,0.5)
    assert events.contacts == [1]
    assert [event["time"] for event in events.turns] == [3,5]

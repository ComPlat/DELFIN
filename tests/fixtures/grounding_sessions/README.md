# Fixture sessions for `bench grounding --sessions`

Synthetic session records in the session_store shape (engine_messages,
model, evidence) built from tests/fixtures/grounding_seeded.json
transcripts: three grounded final answers under modelAlpha, two planted
ungrounded answers and one person-quoted value under modelBeta. Expected
run (`python -m delfin.agent.grounding_bench --sessions
tests/fixtures/grounding_sessions`): modelAlpha flagged 0 of its claims,
modelBeta flags the two planted ones (and the person-quoted one — a known
false positive class the seeded table ranks). No real session, no personal
data: these were generated, not recorded.

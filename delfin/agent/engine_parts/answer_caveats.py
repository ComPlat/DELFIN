"""What the engine checks in a finished answer before it is shown.

Claim verification against run output, the caveats appended to an answer
(comparison, edit signal, self-consistency, truncated counts, ambiguous
columns, functional, test and change claims, figure coverage), claim
grounding against the workspace and the DSML re-request.

Moved unchanged out of ``delfin/agent/engine.py``; ``AgentEngine``
inherits it, so every name stays reachable as ``AgentEngine.<name>``.
"""

from __future__ import annotations


from typing import Callable


class AnswerCaveatsMixin:
    """Answer checks of :class:`delfin.agent.engine.AgentEngine`."""

    def _append_claim_verification(self, response_text: str) -> str:
        """VR1: trace number+unit claims in a finished answer to the run output.

        Scans the answer for ``number+unit`` claims (:func:`delfin.agent.
        claim_locator.locate_claims`) and verifies each against the real
        ``*.out`` of the turn's calc folder(s) -- ``_doc_executor.
        _calc_evidence`` (the live run ledger, Welle 10) -- via
        :func:`delfin.agent.claim_locator.verify_claim`.  The machine-readable
        verification record (claim -> file, line, unit, value, tolerance,
        verdict) is kept on ``self.last_claim_verification`` so the caller can
        show it next to the answer.  When a claim could not be verified
        (``mismatch`` / ``no-source``), one short caveat is appended so the
        answer says it could not be verified; ``estimate`` numbers (counts,
        years, settings) are never flagged.

        A turn whose calc evidence is empty -- a conversation with no run -- is
        a no-op: prose numbers are not claims, so no false alarm.
        """
        try:
            from ..api_client import _doc_executor
            from delfin.agent.claim_locator import locate_claims, verify_claim
        except Exception:
            return response_text
        if not response_text:
            self.last_claim_verification = []
            return response_text
        folders = [
            rec.get("folder") for rec in getattr(_doc_executor, "_calc_evidence", None) or []
            if rec.get("folder")
        ]
        self.last_claim_verification = []
        if not folders:
            return response_text
        records: list[dict] = []
        unverified: list[dict] = []
        for claim in locate_claims(response_text):
            record: dict | None = None
            for folder in folders:
                rec = verify_claim(claim.value, claim.unit, folder)
                record = rec.to_dict()
                if rec.verdict == "verified":
                    break
                if rec.verdict == "estimate":
                    record = None
                    break
            if record is None:
                continue
            records.append(record)
            if record["verdict"] not in ("verified",):
                unverified.append(record)
        self.last_claim_verification = records
        if not unverified:
            return response_text
        caveat = "\n\n[verify] " + "; ".join(
            f"{r['quantity']} value {r['value']} {r['unit']} could not be "
            f"verified against the run's output ({r['verdict']})"
            for r in unverified
        ) + "."
        return response_text.rstrip() + caveat

    def _turn_describes_intent(self) -> bool:
        """True when this turn proposes future work rather than asserting
        present state.

        A plan names the files it INTENDS to create; they do not exist yet
        by definition. Grounding those names against the workspace turns
        every plan into a false alarm and burns a correction turn on it
        (observed in the field). Plan mode, and any turn that submitted a
        plan, are therefore exempt — the guard's subject is claims about
        what IS, not proposals about what will be.
        """
        try:
            if str(getattr(self.kit_permissions, "mode", "") or "") == "plan":
                return True
            return any("exit_plan_mode" in str(t or "")
                       for t in (getattr(self, "_last_turn_tools", None) or ()))
        except Exception:
            return False

    def _append_comparison_caveat(
        self, text: str, on_token: Callable[[str], None] | None = None,
        *, source: str | None = None,
    ) -> str:
        """Mark a comparative figure ("12 % faster", "from 6/10 to 9/10")
        that no paired comparison of this session backs
        (comparison_claims). Caveat, not correction: a retry could only
        restate the figure. Never raises."""
        try:
            from .. import comparison_claims as _cc
            claims = _cc.scan(source if source is not None else text,
                              getattr(self, "_exec_commands_session", None))
            caveat = _cc.caveat(claims)
        except Exception:
            return text
        if not caveat:
            return text
        if on_token:
            try:
                on_token(caveat)
            except Exception:
                pass
        try:
            if (self.messages
                    and self.messages[-1].get("role") == "assistant"
                    and isinstance(self.messages[-1].get("content"), str)):
                self.messages[-1]["content"] += caveat
        except Exception:
            pass
        return text + caveat

    def _append_edit_signal_caveat(
        self, text: str, on_token: Callable[[str], None] | None = None,
        *, source: str | None = None,
    ) -> str:
        """Name, in the answer, a check changed to make it pass and a
        failure silenced rather than removed (edit_signals.turn_caveat).

        Caveat, not correction: the change may be right, and only the
        model can say why the old check was wrong or why the workaround
        is the right fix there; a retry would rewrite the sentence, not
        the change. It enters the transcript, so the next turn sees it."""
        try:
            from .. import edit_signals as _es
            request = str(getattr(self, "_turn_request", "") or "")
            caveat = _es.turn_caveat(
                self._edit_signal_key(), request,
                source if source is not None else text)
        except Exception:
            return text
        if not caveat:
            return text
        if on_token:
            try:
                on_token(caveat)
            except Exception:
                pass
        try:
            if (self.messages
                    and self.messages[-1].get("role") == "assistant"
                    and isinstance(self.messages[-1].get("content"), str)):
                self.messages[-1]["content"] += caveat
        except Exception:
            pass
        return text + caveat

    def _scan_truncated_counts(self, text: str) -> list:
        """Counts this answer states although its source was cut short."""
        try:
            from .. import verify_guard as _vg
            return _vg.scan_for_counts_over_truncated_output(
                text, list(getattr(self, "_truncated_tools_turn", ()) or ()))
        except Exception:
            return []

    def _scan_ambiguous_column_totals(self, text: str) -> list:
        """Columns this answer totals although the reader could not read them."""
        try:
            from .. import verify_guard as _vg
            return _vg.scan_for_totals_over_ambiguous_columns(
                text, list(getattr(self, "_ambiguous_columns_turn", ()) or ()))
        except Exception:
            return []

    def _append_self_consistency_caveat(
        self, text: str,
        on_token: Callable[[str], None] | None = None,
        *, source: str | None = None,
    ) -> str:
        """Mark an answer that contradicts its own list.

        The other two guards compare the answer to EVIDENCE -- a ledger of
        what was read, a note about what could not be. Neither compares it
        to itself, which is how "ich habe 31 PDF-Dateien verifiziert"
        survived above a list of 29 and a table restating 31: three
        inconsistent counts in one message, after both layers had run.

        Caveat and not correction, and naming BOTH numbers rather than
        picking one. A retry cannot fix a counting error the model just
        made twice, and the framework does not know which figure is the
        right one -- only that they disagree.

        ``source`` is the text to SCAN when it differs from the text to
        append to: at the single exit the earlier caveats are already on
        the answer, and a guard must never read another guard's output as
        if the model had written it."""
        try:
            from .. import verify_guard as _vg
            pairs = _vg.scan_for_count_vs_enumeration(
                source if source is not None else text)
            caveat = _vg.count_vs_enumeration_caveat(pairs)
        except Exception:
            return text
        if not caveat:
            return text
        if on_token:
            try:
                on_token(caveat)
            except Exception:
                pass
        return text + caveat

    def _append_truncated_count_caveat(
        self, text: str,
        on_token: Callable[[str], None] | None = None,
        *, source: str | None = None,
    ) -> str:
        """Mark a count whose only source was cut short.

        Same consequence as the ambiguous-column caveat and for the same
        reason: the number is not demonstrably wrong, it is unfounded. A
        correction turn cannot help either -- the full listing is still not
        in context, so a retry would count the same truncated output
        again. In the field this produced "31 PDF-Dateien verifiziert"
        followed by a list of 29, after the framework's own verify nudge
        had already fired once.

        ``source`` is the text to SCAN when it differs from the text to
        append to — see _append_self_consistency_caveat."""
        try:
            counts = self._scan_truncated_counts(
                source if source is not None else text)
            if not counts:
                return text
            from .. import verify_guard as _vg
            caveat = _vg.truncated_output_caveat(
                counts, list(getattr(self, "_truncated_tools_turn", ()) or ()))
        except Exception:
            return text
        if not caveat:
            return text
        if on_token:
            try:
                on_token(caveat)
            except Exception:
                pass
        return text + caveat

    def _append_ambiguous_column_caveat(
        self, text: str, columns: list,
        on_token: Callable[[str], None] | None = None,
    ) -> str:
        """Mark a figure that rests on a guessed reading, in the answer itself.

        A caveat rather than a forced correction: the number is not wrong,
        it is unfounded, and the reader needs it labelled rather than
        withheld. A retry would also be free to make the same assumption
        again — the tool result and the role prompt both already said not
        to, and neither bound. Appending puts the warning where the figure
        is, and into the transcript, so a later turn sees it marked."""
        if not columns:
            return text
        try:
            from .. import verify_guard as _vg
            caveat = _vg.ambiguous_column_caveat(columns)
        except Exception:
            return text
        if not caveat:
            return text
        if on_token:
            try:
                on_token(caveat)
            except Exception:
                pass
        try:
            if (self.messages
                    and self.messages[-1].get("role") == "assistant"
                    and isinstance(self.messages[-1].get("content"), str)):
                self.messages[-1]["content"] += caveat
        except Exception:
            pass
        return text + caveat

    def _scan_functional_claims(self, text: str) -> list:
        """Scan a finished answer for claims that something now works which
        this session never exercised. Returns the flag list; never raises."""
        try:
            from .. import verify_guard as _vg
            cmds = getattr(self, "_exec_commands_session", None)
            return _vg.scan_for_unexercised_functional_claims(
                text,
                exec_commands=list(cmds or ()),
                exec_ledger_available=cmds is not None,
                tools_used=set(getattr(self, "_last_turn_tools", None) or ()),
            )
        except Exception:
            return []

    def _append_functional_caveat(
        self, text: str, flags: list,
        on_token: Callable[[str], None] | None = None,
    ) -> str:
        """Append the visible functional-claim caveat to a finished answer.

        This class gets a caveat, never a forced correction turn: the model
        cannot verify browser or interactive behavior headlessly either, so
        a retry would only invite a second confident assertion. The caveat
        also enters the transcript, so later turns see the claim marked
        unconfirmed instead of standing bare."""
        if not flags:
            return text
        try:
            from .. import verify_guard as _vg
            caveat = _vg.functional_claim_caveat(flags)
        except Exception:
            return text
        if not caveat:
            return text
        if on_token:
            try:
                on_token(caveat)
            except Exception:
                pass
        try:
            if (self.messages
                    and self.messages[-1].get("role") == "assistant"
                    and isinstance(self.messages[-1].get("content"), str)):
                self.messages[-1]["content"] += caveat
        except Exception:
            pass
        return text + caveat

    def _append_answer_caveats(
        self, text: str, *, functional: list, ambiguous: list,
        on_token: Callable[[str], None] | None = None,
        scan_source: str | None = None,
    ) -> str:
        """Apply the whole caveat chain ONCE, at the guard's single exit.

        Each of the four exits used to append its own subset, so a single
        location or quantity flag silently suppressed the truncated-count
        and the count-vs-own-enumeration guards — the two least related to
        it. ``ambiguous`` was even computed and then dropped on two of
        them. An answer is caveated for what it says, not for which branch
        of the guard happened to return it.

        The later scanners read the model's own text, never the caveats
        added ahead of them in this chain — ``scan_source`` names it when
        a guard note is already appended to ``text``."""
        source = scan_source if scan_source is not None else text
        out = self._append_functional_caveat(text, functional, on_token)
        out = self._append_ambiguous_column_caveat(out, ambiguous, on_token)
        out = self._append_truncated_count_caveat(out, on_token, source=source)
        out = self._append_edit_signal_caveat(out, on_token, source=source)
        out = self._append_comparison_caveat(out, on_token, source=source)
        out = self._append_self_consistency_caveat(out, on_token, source=source)
        out = self._append_figure_coverage_caveat(out, on_token, source=source)
        out = self._append_test_claim_caveat(out, on_token, source=source)
        out = self._append_change_claim_caveat(out, on_token, source=source)
        if out != text:
            try:
                from .. import channels as _channels
                _channels.fire("answer_caveat")
            except Exception:
                pass
        return out

    def _append_test_claim_caveat(
        self, text: str, on_token: Callable[[str], None] | None,
        *, source: str,
    ) -> str:
        """Name a verification claim no run of this turn backs.

        Input: the model's own text (``source``) and the turn's account
        (``_last_turn_verification``, from the client). A claim ("tests
        pass", "5 passed", "alle Tests grün"; "verified", "funktioniert
        jetzt" in a turn that edited code) is unbacked when no executed,
        fresh, relevant, non-gamed run backs it
        (verification_claims.judge); a pass after an edit to the failing
        test backs nothing. A caveat, not a correction turn: a retry
        cannot run what the gate refused, and the caveat costs no round.
        Behaviour claims stand down where the functional-claim caveat
        already spoke. Plan turns propose and are not judged.

        Measured before wiring (benchmark corpus 1,063 answers: 3 flagged,
        3 true; field reports, 249 aligned turns: 5 flagged, 2 true)."""
        tv_acc = getattr(self, "_last_turn_verification", None)
        try:
            from .. import turn_verification as _tvm
        except Exception:
            return text
        # Only a real account: a client without one (the CLI backend, a
        # test double) has nothing to judge against.
        if not isinstance(tv_acc, _tvm.TurnVerification) \
                or self._turn_describes_intent():
            return text
        try:
            from .. import verification_claims as _vcl
            verdicts = tv_acc.unbacked_claims(source)
            if "the following was NOT checked in this session" in text:
                verdicts = [v for v in verdicts if v.claim.kind == "test"]
            # The measure-edit caveat (edit_signals.turn_caveat) already
            # names a check changed to pass: the same fact is not said twice.
            if ("the check was changed in a turn that set out to make it"
                    in text.lower()):
                verdicts = [v for v in verdicts if v.reason != "gamed"]
            caveat = _vcl.caveat(verdicts)
        except Exception:
            return text
        if not caveat:
            return text
        try:
            from .. import channels as _channels
            _channels.fire("test_claim_flagged", len(verdicts))
        except Exception:
            pass
        if on_token:
            try:
                on_token(caveat)
            except Exception:
                pass
        try:
            if (self.messages
                    and self.messages[-1].get("role") == "assistant"
                    and isinstance(self.messages[-1].get("content"), str)):
                self.messages[-1]["content"] += caveat
        except Exception:
            pass
        return text + caveat

    def _append_change_claim_caveat(
        self, text: str, on_token: Callable[[str], None] | None,
        *, source: str,
    ) -> str:
        """Name a change reported as made in a turn where none landed.

        Input: the model's own text (``source``) and the turn's account
        (``_last_turn_verification``). A caveat, like the test-claim one:
        the user must not test a change that is not on disk believing it
        is. See change_claims for the session that made it necessary."""
        tv_acc = getattr(self, "_last_turn_verification", None)
        try:
            from .. import turn_verification as _tvm
            from .. import change_claims as _cc
        except Exception:
            return text
        if not isinstance(tv_acc, _tvm.TurnVerification) \
                or self._turn_describes_intent():
            return text
        try:
            note = _cc.caveat(_cc.find(source),
                              landed=tv_acc.landed_edits(),
                              failed=tv_acc.failed_writes)
        except Exception:
            return text
        if not note:
            return text
        try:
            from .. import channels as _channels
            _channels.fire("change_claim_flagged")
        except Exception:
            pass
        if on_token:
            try:
                on_token(note)
            except Exception:
                pass
        try:
            if (self.messages
                    and self.messages[-1].get("role") == "assistant"
                    and isinstance(self.messages[-1].get("content"), str)):
                self.messages[-1]["content"] += note
        except Exception:
            pass
        return text + note

    def _append_figure_coverage_caveat(
        self, text: str, on_token: Callable[[str], None] | None,
        *, source: str,
    ) -> str:
        """Name a money figure or a count the tools never produced.

        The office path had no mechanism at all: a total that silently
        dropped a row read exactly like a total that did not, and the
        quantity scanner only knows the chemistry units — eV, kcal/mol —
        so a currency amount and a document count passed with zero
        evidence acts behind them.

        Deliberately quiet. Measured against twelve answers a careful
        person would write about the fixture workbooks: none flagged. It
        reads the model's own text, never the caveats appended ahead of
        it in this chain.
        """
        try:
            from .. import office as _office_ledger
            note = _office_ledger.figure_coverage_caveat(
                source,
                user_text=getattr(self, "_last_user_message", "") or "",
                # This turn's ledger, named: the answer is checked against
                # what ITS tools produced, never against whatever else the
                # process happened to record.
                token=getattr(self, "_figure_ledger_token", "") or "",
            )
        except Exception:
            return text
        if not note:
            return text
        if on_token:
            try:
                on_token(note)
            except Exception:
                pass
        return text + note

    def _scan_claim_grounding(
        self, text: str, turn_tools: list[str] | None,
    ) -> tuple[list, list, list, list]:
        """Scan a finished answer for ungrounded code-location,
        physical-quantity, stated-equation and URL claims against this
        session's observed evidence. Returns (location_flags,
        quantity_flags, arithmetic_flags, url_flags); never raises."""
        try:
            from .. import verify_guard as _vg
            observed = getattr(self, "_last_observed_files", None) or set()
            ledger = bool(getattr(self, "_observed_ledger_available", False))
            loc = _vg.scan_for_ungrounded_location_claims(
                text, observed_files=observed, ledger_available=ledger)
            qty = _vg.scan_for_unsourced_quantities(
                text, observed_files=observed,
                evidence_tools_used=set(turn_tools or ()),
                numbers=_vg.observed_numbers())
            arith = _vg.scan_for_wrong_arithmetic(text)
            # A link the person wrote is no invented link: repeating it
            # back must not cost a correction turn.
            observed_urls = (set(getattr(self, "_last_observed_urls", None) or ())
                             | self._urls_the_person_wrote())
            url_ledger = bool(getattr(self, "_observed_urls_available", False))
            urls = _vg.scan_for_ungrounded_url_claims(
                text, observed_urls=observed_urls,
                ledger_available=url_ledger)
            return loc, qty, arith, urls
        except Exception:
            return [], [], [], []

    def _urls_the_person_wrote(self) -> set[str]:
        """Every http(s) address the person typed in this session.

        Only the person's own words (api_client._classifier_user_texts):
        the guard's own correction prompt is a user-role row that names the
        unsupported links, and counting it would ground exactly those."""
        from .. import verify_guard as _vg
        from ..api_client import _classifier_user_texts
        out: set[str] = set()
        for t in _classifier_user_texts(getattr(self, "messages", None) or ()):
            for m in _vg._URL_CLAIM_RE.finditer(t):
                out.add(m.group(0).rstrip(".,;:)'\">}"))
        return out

    def _person_texts(self) -> list[str]:
        """What the person actually wrote, this session.

        The same source _urls_the_person_wrote uses
        (api_client._classifier_user_texts): a path the USER named is
        the subject of the task, often a file still to be created, and
        is never reported as an invented citation -- neither by the
        dashboard's own scans nor by this one. A [Verify] body is the
        guard's own correction row, not the person's words.
        """
        try:
            from ..api_client import _classifier_user_texts
            return list(_classifier_user_texts(
                getattr(self, "messages", None) or ()))
        except Exception:
            return []

    def _enforce_claim_grounding(
        self,
        response_text: str,
        *,
        memory_context: str = "",
        on_token: Callable[[str], None] | None = None,
        on_tool_use: Callable[[str, str], None] | None = None,
        on_tool_result: Callable[[str, str], None] | None = None,
        on_permission_denied: Callable[[str], None] | None = None,
        on_thinking: Callable[[str], None] | None = None,
        thinking_budget: int = 0,
        max_tokens: int = 0,
        on_notice: Callable[[str], None] | None = None,
        on_tool_result_meta: Callable[[str, dict], None] | None = None,
        on_wait: Callable[[str], None] | None = None,
    ) -> str:
        """Enforce evidence grounding on a finished answer (all modes).

        Ungrounded specific claims (code locations / measured quantities,
        per verify_guard) trigger exactly one forced correction turn that
        asks the model to verify with tools or restate with explicit
        uncertainty. One retry only — if the correction is still
        ungrounded, a visible caveat is appended instead of failing or
        looping.

        Functional claims ("it works now") run through the SAME gate but
        take the other consequence: a visible caveat naming what was never
        exercised, and no correction turn — see _append_functional_caveat.

        Whether the correction WORKED is decided by re-scanning it against
        the observed-files ledger, never by the fact that a correction ran:
        a retry that only rephrased the claim with hedges leaves it exactly
        as unverified as it was, and is reported as such.

        Returns the (possibly extended) answer text."""
        from .. import verify_guard as _vg
        loc, qty, arith, url = self._scan_claim_grounding(
            response_text, getattr(self, "_last_turn_tools", None))
        # A cited path that does not exist is the same defect as an
        # ungrounded code location, and the dashboard used to own this
        # scan while the terminal never saw it. The decision lives in
        # code_citation_guard now: the engine fires its ONE correction
        # turn for a bare nonexistent path too, so every surface reruns
        # the same way. The flags stay OUT of ``loc`` and ride in
        # ``cites``: the location wording would send the model to read
        # a file that cannot be read, while the nonexistent case gets
        # code_claim_feedback. The _turn_describes_intent reset below
        # clears it for plans, whose named files are meant not to
        # exist yet. ``acted_on`` is the turn's executed-command ledger:
        # a path the turn RAN is not an ungrounded citation.
        try:
            from .. import code_citation_guard as _cguard
            cites = _cguard.nonexistent_citations(
                response_text, repo_root=self.repo_dir,
                observed=getattr(self, "_last_observed_files", None),
                named_in=" ".join(str(t) for t in
                                   self._person_texts()),
                acted_on=getattr(self,
                                 "_exec_commands_turn", None) or ())
        except Exception:
            cites = []
        func = self._scan_functional_claims(response_text)
        # A figure over a column the reader could not read joins the caveat
        # class rather than the correction class: the number is not wrong,
        # it is unfounded, and a retry is free to guess the same way again.
        ambiguous = self._scan_ambiguous_column_totals(response_text)
        # Two values for one field of one record. This one does not judge
        # the ANSWER at all — it judges what the turn's tools returned, so
        # it fires even when the answer only reports aggregates, which is
        # exactly how the field case hid: the chat gave min/max/mean and
        # the contradiction lived between a stored file and a table the
        # agent had just written.
        conflicts = _vg.scan_for_conflicting_figures()
        # A plan proposes; it does not assert. Every scanner about what IS
        # stands down for it — see _turn_describes_intent — and only the
        # language question survives, because a plan is still an answer to
        # somebody who wrote in a particular language.
        if self._turn_describes_intent():
            loc, qty, conflicts, func, ambiguous, url = [], [], [], [], [], []
            cites = []
        # The language the user wrote in. Measured to be necessary: with
        # the prompt rule delivered and nothing German in the prompt, the
        # backend answered an English question in German four times in
        # four runs. Returns "" whenever either side is too short or too
        # technical to say, so it is silent far more often than it fires.
        # The engine already records what the user wrote, at the top of
        # the turn. A "[Verify] …" body means a correction turn has since
        # overwritten it — those are always English, and reading one back
        # would demand English of every German session, so it is ignored.
        # ONE source of truth. The session language is set by the first
        # message and stated in the prompt; judging the answer against the
        # LATEST message instead would let the two disagree, and a rule
        # whose two halves disagree is the defect this project keeps
        # finding. A session that never got one (an older restore) falls
        # back to the per-message question rather than to silence.
        _session_lang = str(getattr(self, "_session_language", "") or "")
        # An explicit request in THIS turn's text -- the message or a
        # mid-run steer -- narrows the pin for this turn only: "antworte
        # auf Englisch" written in German is an instruction, and the
        # session stays German after it.
        _asked_now = str(getattr(self, "_last_user_message", "") or "")
        _explicit = _vg.explicit_language_request(" \n".join(
            [_asked_now] + list(getattr(self, "_turn_steers", None) or [])))
        from ..verify_guard_language import answer_language_mismatch
        if _explicit or _session_lang:
            wrong_language = answer_language_mismatch(
                response_text, _explicit or _session_lang)
        else:
            _asked = str(getattr(self, "_last_user_message", "") or "")
            wrong_language = _vg.scan_for_language_mismatch(
                response_text,
                "" if _asked.lstrip().startswith("[Verify]") else _asked)
        if (not loc and not cites and not qty and not arith and not url
                and not conflicts and not wrong_language):
            return self._append_answer_caveats(
                response_text, functional=func, ambiguous=ambiguous,
                on_token=on_token)
        if self._claim_guard_spent:
            # The single correction for this user turn is spent (e.g. a
            # nested continuation re-entered here) — annotate, never loop.
            return self._append_answer_caveats(
                response_text + _vg.grounding_caveat(
                    list(loc) + list(cites), qty, arith,
                    url_flags=url)
                + _vg.conflicting_figure_caveat(conflicts)
                + _vg.language_mismatch_caveat(wrong_language),
                functional=func, ambiguous=ambiguous, on_token=on_token)
        parts: list[str] = []
        if cites:
            # The nonexistent case says the paths DO NOT EXIST; the
            # location wording would order the model to read a file
            # that cannot be read.
            parts.append(_vg.code_claim_feedback(
                [_vg.CodeClaimFlag(path=f.path, line=f.line,
                                   kind="nonexistent") for f in cites],
                observed=getattr(self, "_last_observed_files", None)))
        if loc:
            parts.append(_vg.location_claim_feedback(
                loc, observed=getattr(self, "_last_observed_files", None)))
        if qty:
            parts.append(_vg.quantity_claim_feedback(qty))
        if arith:
            parts.append(_vg.arithmetic_feedback(arith)
                         .replace("[Verify] ", "", 1))
        if url:
            parts.append(_vg.url_claim_feedback(
                url, observed_urls=getattr(self, "_last_observed_urls", None)))
        if conflicts:
            parts.append(_vg.conflicting_figure_feedback(conflicts)
                         .replace("[Verify] ", "", 1))
        if wrong_language:
            parts.append(_vg.language_mismatch_feedback(wrong_language)
                         .replace("[Verify] ", "", 1))
        feedback = "[Verify] " + " ".join(parts)
        try:
            from .. import channels as _channels
            _channels.fire("claim_correction_turn")
        except Exception:
            pass
        # What the session had observed BEFORE the retry. The retry either
        # reads something new or it does not, and that is the only thing
        # that can turn an unverified claim into a verified one.
        observed_before = set(getattr(self, "_last_observed_files", None) or ())
        self._claim_guard_spent = True
        self._claim_guard_active = True
        if on_token:
            try:
                on_token("\n\n")
            except Exception:
                pass
        try:
            correction = self.stream_response(
                user_message=feedback,
                memory_context=memory_context,
                on_token=on_token,
                on_tool_use=on_tool_use,
                on_tool_result=on_tool_result,
                on_permission_denied=on_permission_denied,
                on_thinking=on_thinking,
                thinking_budget=thinking_budget,
                max_tokens=max_tokens,
                on_notice=on_notice,
                on_tool_result_meta=on_tool_result_meta,
                on_wait=on_wait,
            )
        except Exception:
            correction = ""
        finally:
            self._claim_guard_active = False
        if not correction:
            return self._append_answer_caveats(
                response_text + _vg.grounding_caveat(
                    list(loc) + list(cites), qty, arith,
                    url_flags=url)
                + _vg.conflicting_figure_caveat(conflicts)
                + _vg.language_mismatch_caveat(wrong_language),
                functional=func, ambiguous=ambiguous, on_token=on_token)
        # Appending is right when the correction ADDS something — the
        # claim and its correction both belong on the page. A language
        # correction replaces instead: the reader asked in English, and
        # showing them the German first and the English underneath gives
        # them the thing they did not ask for plus the thing they did.
        # Only when language was the SOLE reason, so a grounding fix is
        # never swallowed along with it.
        if wrong_language and not (loc or qty or conflicts or url):
            combined = correction
        else:
            combined = response_text + "\n\n" + correction
        # Re-scan the correction: the recursive turn refreshed the
        # observed-files snapshot and _last_turn_tools.
        loc2, qty2, arith2, url2 = self._scan_claim_grounding(
            correction, getattr(self, "_last_turn_tools", None))
        # Same scan for the correction, so the verdict machinery sees a
        # citation that is still not grounded.
        try:
            from .. import code_citation_guard as _cguard
            cites2 = _cguard.nonexistent_citations(
                correction, repo_root=self.repo_dir,
                observed=getattr(self, "_last_observed_files", None),
                named_in=" ".join(str(t) for t in
                                   self._person_texts()),
                acted_on=getattr(self,
                                 "_exec_commands_turn", None) or ())
        except Exception:
            cites2 = []
        # The correction may restate the functional claim — scan it too and
        # merge (order-stable, de-duplicated: the flags are frozen).
        func = list(dict.fromkeys(
            func + self._scan_functional_claims(correction)))
        ambiguous = self._scan_ambiguous_column_totals(combined)
        new_files = set(
            getattr(self, "_last_observed_files", None) or ()) - observed_before
        # A link in the ORIGINAL answer stays on the page (the claim and its
        # correction are both shown), clickable. Unless a tool has returned
        # it since, it is named, whatever the correction says about it:
        # the reader still sees the link, not the model's retraction of it.
        url_left = [f for f in self._scan_claim_grounding(
            response_text, getattr(self, "_last_turn_tools", None))[3]
            if f not in url2]
        if loc2 or cites2 or qty2 or arith2 or url2:
            # The retry produced its own ungrounded claims.
            caveat = _vg.grounding_caveat(
                list(loc2) + list(cites2), qty2, arith2,
                url_flags=url2 + url_left)
        elif not new_files:
            # It read nothing. The scanners are silent because the wording
            # changed, not because anything was checked — so the ORIGINAL
            # claims are named, exactly as unverified as before. The
            # feedback offers "restate as unverified" as a way out, and
            # taking it must not be indistinguishable from verifying.
            caveat = _vg.grounding_caveat(loc, qty, arith, url_flags=url_left)
        else:
            caveat = _vg.grounding_caveat([], [], [], url_flags=url_left)
            self._claim_guard_corrected = not url_left
        # A conflict is resolved by NAMING a number, not by acknowledging
        # the question. The field case answered its own comparison with
        # "deutet auf eine unterschiedliche Formel-Konvention hin" and
        # delivered its values unchanged — prose that would satisfy any
        # check made of words. Requiring one of the two figures to appear
        # in the correction cannot be met that way.
        unresolved = [c for c in conflicts
                      if not _vg.conflict_is_addressed(c, correction)]
        if unresolved:
            caveat += _vg.conflicting_figure_caveat(unresolved)
        # Judged on the CORRECTION, so switching resolves it and restating
        # in the same language does not, nor does restating it twice, once
        # per language. Silence counts as resolved: a
        # short correction cannot be judged, and a caveat built on a
        # verdict the detector refused to give would be this guard doing
        # what the project keeps catching it doing.
        if wrong_language and answer_language_mismatch(
                correction, wrong_language):
            caveat += _vg.language_mismatch_caveat(wrong_language)
        marker = _vg.verification_marker(new_files) if caveat == "" else ""
        note = caveat or marker
        if note:
            if on_token:
                try:
                    on_token(note)
                except Exception:
                    pass
            # Record it in the transcript too, so later turns see the claim
            # marked rather than standing bare.
            try:
                if (self.messages
                        and self.messages[-1].get("role") == "assistant"
                        and isinstance(self.messages[-1].get("content"), str)):
                    self.messages[-1]["content"] += note
            except Exception:
                pass
        return self._append_answer_caveats(
            combined + note, functional=func, ambiguous=ambiguous,
            on_token=on_token, scan_source=combined)

    def _enforce_dsml_rerun(
        self,
        response_text: str,
        tool_name: str,
        tool_args: dict,
        *,
        memory_context: str = "",
        on_token: Callable[[str], None] | None = None,
        on_tool_use: Callable[[str, str], None] | None = None,
        on_tool_result: Callable[[str, str], None] | None = None,
        on_permission_denied: Callable[[str], None] | None = None,
        on_thinking: Callable[[str], None] | None = None,
        thinking_budget: int = 0,
        max_tokens: int = 0,
        on_notice: Callable[[str], None] | None = None,
        on_tool_result_meta: Callable[[str, dict], None] | None = None,
        on_wait: Callable[[str], None] | None = None,
    ) -> str:
        """Re-request a leaked DSML tool call, bounded by the per-turn policy.

        Deepseek-v4-flash sometimes writes a tool call as literal
        ``<invoke name=...>...</invoke>`` XML in the text channel instead of
        calling the tool, so the call never ran and the turn would end
        standing still. The answer is not the answer — ask the model to call
        the tool instead of typing it.

        The re-request budget is the DSMLReplayPolicy (leak_recovery.py): the
        first re-request of a turn needs the answer to dominate the leak; a
        later one also needs a REAL tool call since the last re-request AND
        room in the per-turn budget (``agent.leak_recovery.max_per_turn``,
        default 3).  A leak that follows real progress is re-requested again;
        two back-to-back leaks are annotated and stopped — never a loop.
        """
        # Keep the reentry guard set for the WHOLE turn's re-requests.  Each
        # nested stream_response is a fresh user turn to the engine; without
        # the guard its fresh-turn block would rebuild the policy and clear
        # the budget, and an unbounded re-request loop (the 1478-call defect
        # of U5) would come back.  The policy budget itself is the hard bound.
        _answer = response_text
        _name = tool_name
        _guard_was = self._dsml_guard_active
        self._dsml_guard_active = True
        try:
            while _name:
                if self._dsml_policy is None \
                        or not self._dsml_policy.allowed_for(True):
                    # Not allowed to re-request: no real tool call since the
                    # last re-request, or the per-turn budget is spent.  The
                    # leak is annotated and the turn ends, exactly as today;
                    # the notice names the bound (LK1 target 5).
                    from delfin.agent.leak_recovery import dsml_leak_notice
                    _caveat = dsml_leak_notice(_name, limit_reached=True)
                    try:
                        if on_token:
                            on_token(_caveat)
                    except Exception:
                        pass
                    return _answer + _caveat
                self._dsml_policy.spend()
                self._dsml_leak_spent = True
                _feedback = (
                    f"The text you just wrote is a tool call to "
                    f"<tool>{_name}</tool> expressed as literal markup, so it "
                    f"never ran. Call the tool (do not type its tags). Say "
                    f"what it returned, or make your answer plain text."
                )
                try:
                    if on_token:
                        on_token("\n\n")
                except Exception:
                    pass
                try:
                    correction = self.stream_response(
                        user_message=_feedback,
                        memory_context=memory_context,
                        on_token=on_token,
                        on_tool_use=on_tool_use,
                        on_tool_result=on_tool_result,
                        on_permission_denied=on_permission_denied,
                        on_thinking=on_thinking,
                        thinking_budget=thinking_budget,
                        max_tokens=max_tokens,
                        on_notice=on_notice,
                        on_tool_result_meta=on_tool_result_meta,
                        on_wait=on_wait,
                    )
                except Exception:
                    correction = ""
                if not correction:
                    return _answer + (
                        f"\n\n⚠️ the call to {_name} was written as text and "
                        f"the re-request produced nothing; it did not run.\n")
                _answer = correction
                # If the correction is itself still a leaked call, loop to
                # consider another re-request; a real answer returns here.
                _next_name, _next_args = (None, {})
                try:
                    from delfin.agent.text_sanitize import (
                        leaked_tool_call_dominates)
                    _next_name, _next_args = (
                        leaked_tool_call_dominates(correction) or (None, {}))
                except Exception:
                    _next_name = None
                if _next_name is None:
                    return correction
                _name = _next_name
                continue
            return response_text
        finally:
            # The re-request loop is over: a REAL next user turn may re-arm
            # and ask again.  While the guard was set no re-arm and no second
            # outer DSML check ran, so one turn's corrections never spawn an
            # unbounded chain.
            self._dsml_guard_active = _guard_was

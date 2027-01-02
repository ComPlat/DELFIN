"""The ELN tools: three reads, and the writes a person approves.

Input: a tool name, its arguments as a model sent them, and the session's
``KitToolPermissions``. Output: a JSON string, like every other lab tool
(:mod:`delfin.lab.tools`).

==========  ==================================================================
eln_find    the person's collections (element "collections"), one
            collection, or the samples / reactions in it, or the ones a
            question selects -- a READ, nothing changes on the server
eln_read    one element by id with its analyses; a READ
eln_search  finds by structure, text, field or date, and shows comments and
            references (:mod:`delfin.lab.eln_search`); a READ
eln_files   lists the files on an element, the inbox and the reports
            (:mod:`delfin.lab.eln_files`); a READ
eln_download copies files or an export into the agent's workspace. Changes
            nothing in the notebook, but writes on this machine: only where
            the caller hands in the session's own write gate
eln_pending the writes waiting for a person's approval, in words they can
            check; a READ of the lab's own ledger
eln_draft   creates ONE element as a DRAFT; filed for approval, and only a
            person's approval makes the second call send
eln_change  everyday notebook work (:mod:`delfin.lab.eln_work`): creates
            samples, reactions and research plans with structures, amounts
            and texts, changes them, adds analyses with files, and puts
            elements into collections; several linked entries at once
            (:mod:`eln_entries`), edits inside one (:mod:`eln_details`) and
            the other element types (:mod:`eln_elements`); filed for
            approval the same way
eln_attach  attaches ONE file (a run's export, a spectrum) to ONE element, as
            a new analysis; filed for approval the same way, and the grant
            covers the whole file by its sha256
eln_approve REFUSES an agent session. The person's command is
            ``delfin-agent eln approve <id>``; this name exists so a model
            that tries it is told which route is the person's, rather than
            accidentally reaching a helper that would refuse it anyway.
==========  ==================================================================

WHERE THE PERMISSION MODE IS AND IS NOT READ. It is read at exactly one
point -- the refusal in :func:`execute` for a write that has no approval --
and only to SAY that it decides nothing. It never reaches
:mod:`delfin.lab.eln_write`, which takes no mode parameter, so a call in
``bypassPermissions`` files the same approval request as a call in ``plan``.

WHAT A TOOL CANNOT DO. It cannot choose the server: the base URL is the
credential's companion setting (:func:`base_url`), not an argument, so a
prompt that carries a URL cannot redirect a write. It cannot pass a
username, a password or a token. It cannot list an element type the route
table does not cover (``eln_routes`` refuses the (verb, path), and the
refusal is quoted back).
"""

from __future__ import annotations

from pathlib import Path
import fnmatch
import json
import os
import re
from urllib.parse import urlsplit, urlunsplit
from typing import Optional

from . import eln_api, eln_write

#: The names this module answers. Keep in step with
#: ``api_client._LAB_TOOL_NAMES`` and the catalogue schemas; the test
#: ``tests/test_eln_tools_are_wired.py`` holds the three together.
TOOL_NAMES = frozenset({"eln_find", "eln_read", "eln_pending", "eln_draft",
                        "eln_approve", "eln_attach", "eln_change",
                        "eln_send", "eln_search", "eln_files",
                        "eln_download"})

#: Read names only. These need no approval and never write.
READ_NAMES = frozenset({"eln_find", "eln_read", "eln_pending", "eln_search",
                        "eln_files"})

#: The element types a read may ask for. The plural the route spells.
READ_ELEMENTS = ("samples", "reactions", "research_plans", "wellplates",
                 "screens")

#: The settings key the base URL is read from, and the environment variable
#: that overrides it. A URL, never a secret.
BASE_URL_SETTING = "lab.eln.base_url"
BASE_URL_ENV = "DELFIN_ELN_URL"


def _configured_url() -> str:
    """The address as the environment or the settings hold it, unchecked."""
    env = os.environ.get(BASE_URL_ENV, "").strip()
    if env:
        return env
    try:
        from delfin.user_settings import load_settings
        settings = load_settings() or {}
        got = ((settings.get("lab") or {}).get("eln") or {}).get("base_url")
        return str(got or "").strip()
    except Exception:                                   # noqa: BLE001
        return ""


def base_url() -> str:
    """The ELN's address for this installation, or "".

    Read from the environment first (a per-process override for a fake
    server or a throwaway Docker instance), then the user's settings. The
    value is a URL: the credential travels in the Authorization header,
    never in the address, so this is safe to show.

    The configured address is the only host a request goes to, and it is
    held to :func:`normalize_base_url` on every read, not only when a
    person saves it: plain http to another machine, a user name or
    password, or a scheme other than http(s) give "" (nothing is sent).
    """
    try:
        return normalize_base_url(_configured_url())
    except ValueError:
        return ""


#: Paths of Chemotion's web front end. A person copies the address from the
#: browser, where it ends in one of these; the API lives at the origin.
_FRONTEND_PATHS = ("/home", "/mydb", "/welcome", "/about")


def normalize_base_url(text: str) -> str:
    """The ELN address a person typed, as :func:`base_url` stores it.

    Accepts what a browser shows (``https://eln.example.org/home``) and
    returns the address the API is under (``https://eln.example.org``).
    Raises ``ValueError`` for anything that is not one: no scheme or host,
    a scheme other than http(s), plain http to another machine (the token
    travels in a header), or a user name or password in the address.
    An empty text returns "" (the setting is cleared).
    """
    raw = str(text or "").strip()
    if not raw:
        return ""
    if "://" not in raw:
        raw = "https://" + raw
    try:
        parts = urlsplit(raw)
        port = parts.port
    except ValueError as exc:
        raise ValueError(f"not an address: {exc}") from None
    scheme = (parts.scheme or "").lower()
    host = (parts.hostname or "").lower()
    if scheme not in ("http", "https") or not host:
        raise ValueError("the address needs https:// and a host name")
    if parts.username or parts.password:
        raise ValueError("the address must not carry a user name or password; "
                         f"the token is stored separately as {eln_api.TOKEN_NAME}")
    netloc = host if port is None else f"{host}:{port}"
    url = urlunsplit((scheme, netloc, "", "", ""))
    if scheme == "http" and not eln_api.is_loopback(url):
        raise ValueError("use https:// -- over plain http the token would be "
                         "readable on the network (http is only for this machine)")
    path = parts.path.rstrip("/")
    for front in _FRONTEND_PATHS:
        if path == front or path.endswith(front):
            path = path[: -len(front)]
            break
    return url + path.rstrip("/")


def save_base_url(text: str, settings_path=None) -> str:
    """Store the ELN address in the person's settings; return what was stored.

    The value is validated by :func:`normalize_base_url` first, so a refused
    address leaves the settings unchanged.
    """
    url = normalize_base_url(text)
    from delfin.user_settings import load_settings, save_settings
    payload = load_settings(settings_path) or {}
    lab = dict(payload.get("lab") or {})
    eln = dict(lab.get("eln") or {})
    eln["base_url"] = url
    lab["eln"] = eln
    payload["lab"] = lab
    save_settings(payload, settings_path)
    return url


def token_present() -> bool:
    """Is a token stored under :data:`eln_api.TOKEN_NAME`? Never its value."""
    try:
        return bool(_credential(eln_api.TOKEN_NAME))
    except Exception:                                   # noqa: BLE001
        return False


def check_connection(transport=None) -> dict:
    """One read against the configured ELN: does the address and token work?

    Returns ``{"ok", "url", "token", "collections", "error"}``. ``url`` is
    the display form (no user name, no query); ``collections`` lists the
    labels of the person's own collections; ``error`` is the client's
    refusal, which names the credential's NAME and never its value. Sends
    one GET; changes nothing on the server.
    """
    url = base_url()
    result = {"ok": False, "url": eln_api.display_url(url),
              "token": token_present(), "collections": [], "error": ""}
    if not url:
        result["error"] = "no ELN address set"
        return result
    if not result["token"]:
        result["error"] = f"no {eln_api.TOKEN_NAME} stored"
        return result
    try:
        answer = _client(transport=transport).collections()
    except eln_api.ClientError as exc:
        result["error"] = str(exc)
        return result
    own = (answer or {}).get("own") if isinstance(answer, dict) else None
    result["collections"] = [str((c or {}).get("label") or "")
                             for c in (own or []) if isinstance(c, dict)]
    result["ok"] = True
    return result


def _credential(name: str) -> str:
    """The credential store's answer, by NAME. The only route to a secret."""
    from delfin.agent.credential_read import read_credential
    return read_credential(name)


def _client(transport=None) -> eln_api.Client:
    url = base_url()
    if not url and _configured_url():
        try:
            normalize_base_url(_configured_url())
        except ValueError as exc:
            raise eln_api.ClientError(
                f"the configured ELN address is refused: {exc}; fix "
                f"{BASE_URL_SETTING} or {BASE_URL_ENV}") from None
    if not url:
        raise eln_api.ClientError(
            f"no ELN address configured; set {BASE_URL_SETTING} (environment "
            f"{BASE_URL_ENV} overrides it). The credential is separate: store "
            f"it as {eln_api.TOKEN_NAME}.")
    return eln_api.Client(url, _credential, transport=transport)


def _dump(obj) -> str:
    return json.dumps(obj, default=str, indent=1, sort_keys=True)


def _refuse_secret_path(path: str) -> Optional[dict]:
    """The agent's own deny list, applied before this tool reads anything.

    ``eln_attach`` reads a path off the tool call. The agent's file tools
    already refuse a deny-listed path (``*.key``, ``.ssh/**``,
    ``credentials*``, ``.netrc``, ``.env*`` ...), and that gate is the whole
    reason a key cannot be pulled into a conversation. A second reader without
    it is that gate missing, so this asks the same list rather than growing a
    second one: the globs come from ``api_client``, and the check is done on
    the path AS GIVEN and on its resolved form, because ``~/.ssh/id_rsa`` and
    its target are the same file under a different spelling.

    Returns the refusal dict, or None when the path is not deny-listed. A path
    that cannot be resolved is refused too: "I could not tell" is not a pass.
    """
    from pathlib import Path as _Path

    from delfin.agent.api_client import _DEFAULT_PATH_DENY_GLOBS as globs

    raw = str(path)
    try:
        resolved = _Path(raw).expanduser().resolve()
    except Exception:                                   # noqa: BLE001
        return {"error": f"cannot resolve {raw!r}, so it is not read",
                "code": "refused_path"}
    for candidate in (raw, str(resolved), resolved.name):
        rel = candidate.replace("\\", "/")
        low = rel.lower()
        for g in globs:
            if fnmatch.fnmatch(rel, g) or fnmatch.fnmatchcase(low, g.lower()):
                return {
                    "error": (f"{raw!r} matches the deny list entry {g!r}; "
                              "this tool does not read it. Nothing was read "
                              "and nothing was filed. Attach a file the lab "
                              "actually produced (a run export, a spectrum) "
                              "rather than a credential or a key."),
                    "code": "refused_path",
                    "matched": g,
                }
    return None


# ---------------------------------------------------------------------------
# The questions
# ---------------------------------------------------------------------------

#: An InChIKey is 14 uppercase letters, a hyphen, 10 letters, a hyphen, and
#: one character that is a letter or a digit (the protonation block). The
#: InChI Trust's own format; the same shape the ontology's chemistry pack
#: declares. Written here rather than imported from ``delfin.ontology``:
#: the ontology is foundation step 1 and stays unmounted until step 3
#: (``docs/ONTOLOGY.md``), which
#: ``tests/test_the_foundation_ledger_records_the_ontology_as_step_one.py``
#: measures.
_INCHIKEY_RE = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z0-9]$")


def _structure_key(args: dict) -> dict:
    """The InChIKey a ``smiles=``/``inchikey=`` argument asks for.

    Returns ``{"key": <27-char InChIKey>}``, or ``{"error": <sentence>}``
    when there is no structure to search for and none could be derived.
    ``{}`` (both arguments absent) means "no structure question at all" and
    the caller searches by name as it always did.

    WHY A ``SMILES`` IS CANONICALISED FIRST. The server stores one InChIKey
    per molecule, so a SMILES is only useful once it is that same key: two
    spellings of benzaldehyde (``O=Cc1ccccc1``, ``c1ccccc1C=O``) must reach
    the server as ONE value, or a sample already in the notebook is "not
    found" because the person typed the ring the other way round.

    The parse is :func:`delfin.lab.scheme_check._species`, this package's
    one RDKit parse-and-sanitise: it bounds the input, refuses a wildcard
    atom, and answers without RDKit by saying what to install. Its verdict
    already carries ``inchikey``. A structure it refuses is refused here
    with its own sentence -- an unparseable SMILES sent to the server as a
    string search would come back "no rows", which reads as "this molecule
    is not in the notebook" when the truth is "that was not a molecule".

    A caller-supplied ``inchikey=`` is checked for its SHAPE against
    :data:`_INCHIKEY_RE` -- the InChI Trust's own form: 14 letters, a
    hyphen, 10 letters, a hyphen, one letter-or-digit protonation block.
    """
    smiles = str(args.get("smiles") or "").strip()
    wanted = str(args.get("inchikey") or "").strip().upper()
    if not smiles and not wanted:
        return {}
    if smiles and wanted:
        return {"error": "give smiles= or inchikey=, not both: one structure "
                         "per search, so the answer cannot be about two"}
    if wanted:
        if not _INCHIKEY_RE.match(wanted):
            return {"error": f"{wanted!r} is not an InChIKey "
                             "(expected AAAAAAAAAAAAAA-BBBBBBBBBB-C)"}
        return {"key": wanted}
    from . import scheme_check
    entry = scheme_check._species(smiles)
    if not entry.get("ok"):
        return {"error": f"not a structure RDKit can parse: "
                         f"{entry.get('error') or 'unknown reason'}; nothing "
                         "was searched. Send a valid SMILES, or the "
                         "molecule's InChIKey as inchikey=."}
    key = str(entry.get("inchikey") or "")
    if not key:
        return {"error": "RDKit parsed this SMILES but produced no InChIKey, "
                         "so there is nothing to look it up by"}
    return {"key": key, "canonical_smiles": entry.get("canonical_smiles"),
            "formula": entry.get("formula")}


def _find(args: dict, transport=None) -> dict:
    """A collection with its contents, a search across one, or a STRUCTURE.

    Three shapes, because a chemist asks three things: "what is in
    collection X" (``collection``), "which samples in X have no analysis"
    (a filter, encoded as the search body the server takes), and "is this
    molecule already in the notebook, whatever it was called"
    (``smiles``/``inchikey``).

    The structure search is the third because a sample's NAME is the one
    thing about it a person is free to choose: benzaldehyde bought in 2024
    and made in 2026 are both the same molecule under two names, and the
    question "do we already have this?" is about the molecule.
    """
    client = _client(transport)
    collection = str(args.get("collection") or "").strip()
    element = str(args.get("element") or "").strip() or "samples"
    if element in ("collections", "collection") and not collection:
        # "Which collections do I have?" -- the first question a person
        # asks, and the one a search cannot answer: the server's search
        # needs a collection id (HTTP 400 without one). The agent had no
        # way to the list `delfin-agent eln collections` prints.
        return {"element": "collections", **_collections(client)}
    query = args.get("query")
    if isinstance(query, str) and query.strip():
        try:
            query = json.loads(query)
        except ValueError:
            return {"error": f"query must be a JSON object, not {query!r}"}
    if query is not None and not isinstance(query, dict):
        return {"error": "query must be a JSON object"}

    structure = _structure_key(args)
    if structure.get("error"):
        return {"error": structure["error"], "element": element}

    out: dict = {"element": element}
    # ``resolved`` is the collection ROW the search is scoped to; the plain
    # search below wants only its id, the structure search reports it.
    resolved: Optional[dict] = None
    if collection:
        resolved = eln_api.resolve_collection(client, collection)
        out["collection"] = {"id": resolved.get("id"),
                             "label": resolved.get("label")
                                      or resolved.get("name")}
    kind = _other_kind(element)
    if kind and kind not in ("wellplate", "screen"):
        return _find_other(client, kind, query or {}, resolved, out, args)
    if structure:
        # A search must name a collection the account can reach
        # (``search_api.rb``: ``requires :collection_id``, and
        # ``CollectionHelpers#set_var`` resolves it with
        # ``Collection.accessible_for(current_user).find(c_id)``). When the
        # person named none, the account's own root collection is the one
        # that holds everything -- the locked ``All`` collection
        # (``collection.rb``: ``label: 'All', is_locked: true``), which the
        # collection listing serves like any other own collection. The row
        # it resolved to is reported so the answer says what was searched.
        if resolved is None:
            resolved = _all_collection(client)
            if resolved is not None:
                out["collection"] = {"id": resolved.get("id"),
                                     "label": resolved.get("label"),
                                     "why": "no collection was named, so "
                                            "the account's own 'All' "
                                            "collection was searched"}
        if resolved is None:
            return {**out, "error": "no collection to search: name one with "
                                    "collection=, or make sure the account "
                                    "has its own 'All' collection",
                    **_collections(client)}
        out["structure"] = {"query_inchikey": structure["key"],
                            "matched_by": "molecule.inchikey",
                            "exact": "each row's own molecule.inchikey is "
                                     "compared with this key; the server's "
                                     "text search only narrows the "
                                     "candidates"}
        if structure.get("canonical_smiles"):
            out["structure"]["query_smiles"] = structure["canonical_smiles"]
        if structure.get("formula"):
            out["structure"]["formula"] = structure["formula"]
        body = eln_api.search_body(
            collection_id=resolved.get("id"),
            query=_structure_query(structure["key"]))
        rows = client.search_all(element, body, max_pages=int(
            args.get("max_pages") or 20))
        return _structure_answer(element, rows, structure["key"], out)

    if element in ("research_plans", "research_plan"):
        # The search API has no route for research plans.
        if resolved is None:
            return {"error": "research plans are listed per collection: pass "
                             "`collection` (its name or id), one of those "
                             "listed", **_collections(client)}
        plans = client.research_plans(resolved.get("id"), max_pages=int(
            args.get("max_pages") or 20))
        out["rows"] = [{"id": p.get("id"), "name": p.get("name"),
                        "short_label": p.get("short_label"),
                        "created_at": p.get("created_at"),
                        "updated_at": p.get("updated_at")} for p in plans]
        out["count"] = len(plans)
        out["population"] = (f"{len(plans)} research plans in collection "
                             f"{out['collection']['label']!r}")
        if query:
            out["note"] = ("research plans cannot be searched on the server; "
                           "these are all plans of the collection")
        return out

    if resolved is not None:
        body = eln_api.search_body(collection_id=resolved.get("id"),
                                   query=query)
    else:
        # No collection was named: the body is still built by the one
        # builder (the w277 rule both packages merge), so a query that
        # carries its own ``collection_id`` keeps it. A search with
        # neither is refused here, with the collections, rather than as
        # the server's 400 (#1161).
        body = eln_api.search_body(query=query)
    if body.get("collection_id") is None:
        # Refused here rather than by the server's 400: the answer names
        # the collections, so the next call can pick one.
        return {"error": "a search needs a collection: pass `collection` "
                         "(its name or id), one of those listed",
                **_collections(client)}
    # #1161's default selection rides with a search the caller gave no
    # query of its own: the server requires the key (``requires
    # :selection``), and the empty pattern answers the whole collection.
    # A caller-supplied query keeps the selection it carried (the builder
    # keeps it; see test_a_selection_the_caller_gave_is_kept).
    if not body.get("selection"):
        body["selection"] = dict(eln_api.DEFAULT_SELECTION)
    rows = client.search_all(element, body, max_pages=int(
        args.get("max_pages") or 20))
    if args.get("in_full") and element.startswith(("sample", "reaction")):
        # The list leaves out analyses, amounts and materials, so a question
        # about them reads each element.
        if len(rows) > _FULL_READS:
            return {**out, "error": f"{len(rows)} {element} are too many to "
                                    f"read one by one (at most {_FULL_READS})"
                                    "; narrow the search with query"}
        rows = [client.element(element, r.get("id")) for r in rows
                if isinstance(r, dict)]
    elif rows and element.startswith("reaction"):
        out["note"] = ("a list does not carry materials; eln_read shows them "
                       "for one reaction, in_full=true for all of these")
    elif any(isinstance(r, dict) and "container" not in r for r in rows):
        out["note"] = ("the list does not say which samples have an "
                       "analysis; ask again with in_full=true")
    out["rows"] = _condense(element, rows)
    out["count"] = len(out["rows"])
    out["population"] = (
        f"{len(out['rows'])} {element} the server returned for this search"
        + (f" in collection {out['collection']['label']!r}"
           if out.get("collection") else ""))
    if not rows:
        out["note"] = ("no row matched. The search body the server got was "
                       f"{body!r}; an empty answer can also mean the element "
                       "is not visible to this account")
    return out


def _other_kind(element: str) -> str:
    """The name in ``eln_element_io.KINDS`` that ``element`` means, or ""."""
    from . import eln_element_io
    text = element.lower().replace("-", "_").replace(" ", "_")
    for name, kind in eln_element_io.KINDS.items():
        if text in (name, kind.plural):
            return name
    return "generic_element" if text == "generic_classes" else ""


def _find_other(client, kind: str, query: dict, collection: Optional[dict],
                out: dict, args: dict) -> dict:
    """The list of an element type the search has no block for."""
    from . import eln_element_io, eln_elements_more
    if kind == "generic_element":
        classes = eln_elements_more.classes(client)
        named = str(query.get("class") or "").strip()
        if not named or out["element"] == "generic_classes":
            return {**out, "classes": [
                {"name": c.get("name"), "label": c.get("label")}
                for c in classes],
                "note": "generic elements are listed per class: query="
                        '{"class": NAME}, with a collection'}
        if collection is None:
            return {**out, "error": "name the collection as well"}
    else:
        named = ""
    pages = max(1, min(int(args.get("max_pages") or 20), 40))
    rows, complete = eln_element_io.listing(
        client, kind, (collection or {}).get("id"), klass=named,
        max_pages=pages)
    out["rows"] = [{k: v for k, v in {
        "id": r.get("id"), "name": eln_element_io.label(r),
        "short_label": r.get("short_label"),
        "updated_at": r.get("updated_at")}.items() if v not in (None, "")}
        for r in rows]
    out["count"] = len(rows)
    out["population"] = (
        f"{len(rows)} {out['element']} in "
        + (f"collection {out['collection']['label']!r}" if collection
           else "this account's own collections"))
    if not complete:
        out["more"] = f"there are more than these {len(rows)}"
    return out


#: How many elements one search may read in full, one request each.
_FULL_READS = 100


def _collections(client) -> dict:
    """The person's collections, own and shared, as id and label."""
    answer = client.collections() or {}

    def rows(key: str) -> list:
        return [{"id": (c or {}).get("id"),
                 "label": (c or {}).get("label") or (c or {}).get("name")}
                for c in (answer.get(key) or []) if isinstance(c, dict)]

    own, shared = rows("own"), rows("shared_with_me")
    return {"collections": own, "shared_with_me": shared,
            "count": len(own) + len(shared)}


def _all_collection(client) -> Optional[dict]:
    """The account's own locked root collection, by its label ``All``.

    ``collection.rb`` looks it up as
    ``find_by(user_id: user_id, label: 'All', is_locked: true)``, so that
    is the row this asks the listing for. ``None`` when the account has
    none -- the caller then says which collections it DID see, rather than
    searching nothing and answering "not in the notebook".
    """
    own = [row for row in ((client.collections() or {}).get("own") or [])
           if isinstance(row, dict)]
    for row in own:
        if str(row.get("label") or "").strip().lower() == "all":
            return row
    return None


def _structure_query(inchikey: str) -> dict:
    """The search body that asks the server for this InChIKey's samples.

    ``search_api.rb``'s ``:search_params`` nests the question under
    ``selection``: ``search_by_method`` names the field to match and
    ``name`` carries the value (``search_elements`` passes
    ``params[:selection][:name]`` into ``Sample.search_by('inchikey', ...)``,
    the ``pg_search_scope :search_by_inchikey`` on ``molecule.inchikey``).
    """
    return {"selection": {"search_by_method": "inchikey", "name": inchikey}}


def _molecule_of(row: dict) -> Optional[dict]:
    """The row's ``molecule`` as the entity exposes it, or None.

    ``SampleEntity`` exposes ``molecule`` through ``Entities::MoleculeEntity``
    only above sample detail level 0; below it the server answers exactly
    ``{molecular_weight, exact_molecular_weight}`` and says nothing about
    the structure. A dict without ``inchikey`` is therefore "this row does
    not say", which is the third answer and not "no molecule".
    """
    molecule = row.get("molecule")
    return molecule if isinstance(molecule, dict) else None


def _structure_answer(element: str, rows: list, wanted: str,
                      out: dict) -> dict:
    """The answer to a structure search: what matched, and what could not say.

    The server's answer is a CANDIDATE SET, never a proof of equality:
    ``pg_search`` matches tokens, and the same scope is what a substring
    search uses. So every row the server returned is compared on its own
    ``molecule.inchikey`` here, and only an equal key is a match. A row
    whose molecule the server withheld lands in ``undetermined`` with the
    reason -- counting it as a match would be a guess, and counting it as
    "absent" would be a wrong answer of the other kind.
    """
    matches: list = []
    undetermined: list = []
    for item in _condense(element, rows):
        got = str(item.get("inchikey") or "").strip().upper()
        if not got:
            # ``_condense`` answers None for "the server did not say" and
            # "" for "it said a molecule with no key"; neither can be
            # compared, and neither is evidence of absence.
            undetermined.append({**item, "why":
                "the server did not give this row's molecule an InChIKey, "
                "so it cannot be compared (a sample detail level of 0 "
                "withholds the molecule); eln_read on this id, or a "
                "collection with a higher detail level, answers it"})
            continue
        if got == wanted:
            matches.append(item)
        else:
            # The server narrowed by tokens and this row is a different
            # molecule that shares one. Named explicitly, so the count of
            # candidates is visible next to the count of matches.
            undetermined.append({**item, "why":
                "the server returned this row as a candidate, but its "
                "InChIKey differs from the one asked for"})
    out["rows"] = matches
    out["count"] = len(matches)
    out["candidates"] = len(rows)
    if undetermined:
        out["undetermined"] = undetermined
    out["population"] = (
        f"{len(matches)} of {len(rows)} returned {element} carry the "
        f"InChIKey {wanted}"
        + (f" in collection {out['collection']['label']!r}"
           if out.get("collection") else ""))
    one = element[:-1] if element.endswith("s") else element
    if matches:
        out["answer"] = (f"{len(matches)} {one} with exactly this structure: "
                         + ", ".join(str(m.get("name") or m.get("id"))
                                     for m in matches))
    elif rows:
        out["answer"] = (f"none of the {len(rows)} rows the server returned "
                         f"carries the InChIKey {wanted}")
    else:
        out["answer"] = (f"no {element} in this collection carries the "
                         f"InChIKey {wanted}, or the collection holds none "
                         "this account may read")
    return out


def _condense(element: str, rows: list) -> list:
    """The fields a chemist asks about, per row, from what the entity exposes.

    Read from the entities' own ``expose`` lists
    (:data:`eln_api.SOURCES`): a sample carries ``name``, ``short_label``,
    ``external_label``, ``sum_formula`` and a ``container`` whose children
    are its analyses; a reaction carries ``name``, ``short_label``,
    ``status`` and its material lists. Everything else is dropped: a
    transcript full of molfiles is a transcript nobody reads.
    """
    out: list = []
    for row in rows:
        if not isinstance(row, dict):
            out.append({"row": str(row)})
            continue
        item = {
            "id": row.get("id"),
            "name": row.get("name") or row.get("short_label"),
            "short_label": row.get("short_label"),
            "external_label": row.get("external_label"),
            "type": row.get("type"),
        }
        if element.startswith("sample"):
            item["sum_formula"] = row.get("sum_formula")
            # The molecule the row carries, when it carries one. Three
            # answers again: None (the server withheld it -- a sample detail
            # level of 0 returns only two weights), a dict with
            # ``inchikey``/``cano_smiles`` (what a structure search compares
            # against and what a name search should show), or a dict without
            # a key (the notebook has the row but no structure for it).
            molecule = _molecule_of(row)
            item["inchikey"] = (str(molecule.get("inchikey") or "")
                                or None) if molecule is not None else None
            if molecule is not None and molecule.get("cano_smiles"):
                item["cano_smiles"] = molecule.get("cano_smiles")
            names = _analysis_names(row)
            # None is a THIRD answer, not an absence: the row does not say
            # whether this sample has an analysis, and reporting it as
            # "has none" would answer the chemist's question wrongly.
            item["analyses"] = names
            item["has_analysis"] = None if names is None else bool(names)
        elif element.startswith("reaction"):
            item["status"] = row.get("status")
            for key in ("reactants", "products", "solvents",
                        "starting_materials"):
                value = row.get(key)
                # The list form empties these whatever the reaction holds.
                if isinstance(value, list) and value:
                    item[key] = [_material_name(m) for m in value]
        else:
            item["body"] = bool(row.get("body"))
        out.append(item)
    return out


def _material_name(material) -> str:
    if not isinstance(material, dict):
        return str(material)
    for key in ("name", "short_label", "id"):
        if material.get(key) is not None:
            return str(material[key])
    return "?"


def _analysis_names(row: dict) -> Optional[list]:
    """The analysis kinds a sample carries, or None when the row cannot say.

    ``Entities::SampleEntity`` exposes ``container`` at level 0, so a row
    that carries no ``container`` key was serialised for a LIST
    (``displayed_in_list``) or withheld it -- and an empty list then means
    "no analyses", which is the one answer a chemist must not be given
    wrongly: "which samples have no analysis" would name every sample in a
    list answer.

    So there are three outcomes, and they are not the same answer:
    ``None`` = this row does not say (read the element itself); ``[]`` = it
    says there are none; a list of kinds = these are its analyses.

    An analysis is a child container with ``container_type == 'analysis'``
    whose ``extended_metadata.kind`` names the technique
    (``container_entity.rb``'s ``expose :children`` and its
    ``extended_metadata[:kind]`` mapping).
    """
    if "container" not in row:
        return None
    container = row.get("container")
    if not isinstance(container, dict):
        return None
    names: list = []
    for child in container.get("children") or []:
        if not isinstance(child, dict):
            continue
        kind = ""
        meta = child.get("extended_metadata")
        if isinstance(meta, dict):
            kind = str(meta.get("kind") or "")
        if child.get("container_type") == "analysis" or kind:
            names.append(kind or str(child.get("name") or "analysis"))
    return names


def _read(args: dict, transport=None) -> dict:
    """One element by id, in full: its materials, texts and analyses."""
    from . import eln_work
    client = _client(transport)
    element = str(args.get("element") or "").strip() or "samples"
    element_id = args.get("id")
    if element_id in (None, ""):
        return {"error": "eln_read needs an id; eln_find lists the ids in a "
                         "collection"}
    kind = _other_kind(element)
    if kind:
        from . import eln_element_io, eln_elements
        return {"element": element, "id": element_id, "row": eln_elements.view(
            kind, eln_element_io.load(client, kind, element_id))}
    row = client.element(element, element_id)
    out = {"element": element, "id": element_id,
           "row": eln_work.readable(row)}
    if isinstance(row.get("container"), dict):
        found = eln_work.analyses(row)
        # The kind names stay as they were; the details carry text and files.
        out["analyses"] = _analysis_names(row)
        out["analysis_details"] = found
        out["has_analysis"] = bool(out["analyses"] or found)
    else:
        out["analyses"] = out["has_analysis"] = None
        out["note"] = ("this answer carries no container, so it does not "
                       "say whether the element has an analysis")
    return out


def _pending(args: dict, transport=None) -> dict:
    """The writes waiting for a person, and those approved but not sent."""
    def row(rec: dict) -> dict:
        return {
            "id": rec.get("id"),
            "what": eln_write.describe(
                rec.get("element", ""), {"name": rec.get("name"),
                                         "collection_id": rec.get("collection_id"),
                "changes": rec.get("changes")}),
            "server": rec.get("base_url"),
            "expires_in_s": max(0, int(rec.get("expires", 0)
                                       - eln_write._now())),
        }

    rows = [{**row(rec),
             "approve_with": f"delfin-agent eln approve {rec.get('id')}"}
            for rec in eln_write.pending()]
    ready = [{**row(rec),
              "send_with": eln_write.how_to_send(rec)}
             for rec in eln_write.approved()]
    return {"pending": rows, "count": len(rows),
            "approved_not_sent": ready, "approved_count": len(ready),
            "note": ("approving is a person's action; an agent session "
                     "cannot do it, and no permission mode can")}


def _smiles_in(node, depth=0):
    """Every SMILES a row carries, however it is spelled or nested.

    ``smiles``, ``SMILES``, ``cano_smiles``, ``{"molecule": {"smiles":
    ...}}``: reading only the key ``smiles`` let a differently spelled one
    pass under a flag that was supposed to cover it (review of #1018). A row
    may also be a BARE string (``{"reactants": ["CCO"]}``), which is yielded
    as it is -- the caller decides whether it is a SMILES or an id.

    A generator, so a caller that wants one structure does not walk a whole
    material tree first. Depth-capped: the shape comes from a model's tool
    call, and an arbitrarily deep one must not recurse the process away.
    """
    if depth > 6:
        return
    if isinstance(node, str):
        yield node
    elif isinstance(node, dict):
        for k, v in node.items():
            if isinstance(v, str) and "smiles" in str(k).lower():
                yield v
            elif isinstance(v, (dict, list, tuple)):
                yield from _smiles_in(v, depth + 1)
    elif isinstance(node, (list, tuple)):
        for v in node:
            yield from _smiles_in(v, depth + 1)


def _ids_in(materials) -> list:
    """The sample ids a reaction draft's ``materials`` already reference.

    Two established shapes name an existing sample: a bare id
    (``{"reactants": [11]}``, or ``["11"]`` -- the shape
    ``eln_write.draft_body`` documents and the exporter writes), and the
    object the route reads back (``{"reactants": [{"id": 11}]}``). A
    material that names a SMILES instead references no element yet, which is
    exactly the case the duplicate lookup exists for.
    """
    out: list = []
    if not isinstance(materials, dict):
        return out
    for value in materials.values():
        rows = value if isinstance(value, (list, tuple)) else [value]
        for row in rows:
            candidate = row.get("id") if isinstance(row, dict) else row
            if isinstance(candidate, bool) or candidate is None:
                continue
            if isinstance(candidate, int):
                out.append(candidate)
            elif isinstance(candidate, str) and candidate.strip().isdigit():
                out.append(int(candidate.strip()))
    return out


def _materials_beyond_checked_scheme(materials, verdict) -> list:
    """SMILES the written materials carry that the CHECKED scheme lacks.

    A reaction draft's ``materials`` may name structures by SMILES (the
    shape a model writes when it builds the materials from the same page
    reading). The scheme check covers the structures in the ``scheme``
    argument; if a materials entry's SMILES is not one of them, the pass
    verdict certifies a set that is not the set being written -- exactly
    the misread-ring scenario the check exists for. Id-referenced
    materials (``{"reactants": [12]}``, the shape the route reads back)
    carry no SMILES and add no obligation. Canonical comparison, so a
    re-ordered spelling of a checked structure is not a mismatch.
    """
    if not isinstance(materials, dict) or not materials:
        return []
    from . import scheme_check
    checked = set()
    for side in scheme_check.SIDES:
        for entry in (verdict.get("species") or {}).get(side, []):
            if entry.get("ok"):
                checked.add(entry.get("canonical_smiles") or entry["smiles"])

    out: list = []
    for value in materials.values():
        rows = value if isinstance(value, (list, tuple)) else [value]
        found = [r for r in rows if isinstance(r, str)]
        for row in rows:
            if isinstance(row, (dict, list, tuple)):
                found.extend(_smiles_in(row))
        for smiles in found:
            if not isinstance(smiles, str) or not smiles.strip():
                continue
            entry = scheme_check._species(smiles)
            canon = (entry.get("canonical_smiles") or smiles)
            if canon not in checked:
                out.append(smiles)
    return out


def _material_smiles(materials) -> list:
    """The SMILES a reaction draft's ``materials`` carry, deduplicated.

    Every entry goes through :func:`_smiles_in`, so a material written as
    ``{"smiles": "..."}``, ``{"SMILES": "..."}``, ``{"molecule": {...}}`` or a
    bare ``"CCO"`` is found. A bare value that is really an id (``"11"``) is
    not a SMILES and is skipped: the two shapes share a list, and a lookup
    for the string ``"11"`` would ask the server about a structure nobody
    wrote.
    """
    out: list = []
    seen: set = set()
    if not isinstance(materials, dict):
        return out
    for value in materials.values():
        rows = value if isinstance(value, (list, tuple)) else [value]
        for row in rows:
            for smiles in _smiles_in(row):
                if not isinstance(smiles, str):
                    continue
                text = smiles.strip()
                if not text or text.isdigit() or text in seen:
                    continue
                seen.add(text)
                out.append(text)
    return out


def _same_structure(a: str, b: str) -> bool:
    """Do two spellings name one molecule? Canonical SMILES where RDKit can say.

    ``scheme_check._species`` is the tree's ONE SMILES canonicaliser (it is
    what the scheme check and the materials guard already compare with), so a
    re-ordered spelling of a structure is not reported as two structures.
    When a SMILES cannot be parsed there is no canonical form, and the two
    are then NOT called the same: a duplicate a chemist is told to reuse must
    not be a guess.
    """
    from . import scheme_check
    left, right = scheme_check._species(a), scheme_check._species(b)
    if not (left.get("ok") and right.get("ok")):
        return False
    canon_l = left.get("canonical_smiles") or left.get("smiles")
    canon_r = right.get("canonical_smiles") or right.get("smiles")
    return bool(canon_l) and canon_l == canon_r


def _amount_of(row: dict) -> dict:
    """``{"value": ..., "unit": ...}`` as the row states it, else null fields.

    ``sample_api.rb`` declares ``target_amount_value`` and
    ``target_amount_unit`` ``requires`` on a create, so a row created through
    this client has both. A row that says neither is reported as null rather
    than as zero: "no amount recorded" and "0 g" are different answers, and
    the second one would be an invented measurement.
    """
    return {"value": row.get("target_amount_value"),
            "unit": row.get("target_amount_unit")}


def _formula_of(smiles: str) -> Optional[str]:
    """The molecular formula of one SMILES, or None when it cannot be parsed."""
    from . import scheme_check
    entry = scheme_check._species(smiles)
    return entry.get("formula") if entry.get("ok") else None


#: How many rows one duplicate lookup may follow. The lookup runs before a
#: write is filed, so it is a read on the critical path of every draft; a
#: collection larger than this is not compared row by row on a guess.
_DUPLICATE_MAX_PAGES = 5

#: The collection columns that hold an element's SMILES. ``cano_smiles`` is
#: Chemotion's canonical form; ``smiles`` is what a sample created from this
#: client's own fields carries. Both are read, and which one a server answers
#: with is not guessed at: a row with neither is compared by formula only.
_STRUCTURE_KEYS = ("cano_smiles", "smiles")


def _row_smiles(row: dict) -> str:
    # The server keeps them on the row's molecule (``molecule_entity.rb``).
    for holder in (row, _molecule_of(row) or {}):
        for key in _STRUCTURE_KEYS:
            value = holder.get(key)
            if isinstance(value, str) and value.strip():
                return value.strip()
    return ""


def _duplicates(client, element: str, collection_id, structures) -> list:
    """The elements already in ``collection_id`` that name one of ``structures``.

    This is the check that stops a second copy of a sample being filed as if
    the first did not exist. It is a READ through the one search-body builder
    (:func:`eln_api.search_body`), scoped to the target collection, and it
    compares by CANONICAL SMILES -- so a different spelling of the same
    molecule is found -- falling back to the molecular formula for a row whose
    structure the entity does not expose as SMILES.

    An EMPTY ``structures`` asks the server nothing: a draft that names no
    structure cannot have a duplicate, and a lookup would be a round-trip on
    every name-only draft that could not answer anything.

    Each match is ``{"id", "name", "amount", "structure", "matched_by"}`` --
    what the agent needs to say "this already exists, reuse it or create a
    second one", and how it was matched, so a formula-only match is not
    reported as if the structure had been compared.
    """
    wanted = [s for s in (structures or []) if isinstance(s, str) and s.strip()]
    if not wanted:
        return []
    if collection_id is None or collection_id == "":
        # No collection, no population: the server requires a collection_id on
        # this route, and "everything you can see" is not the question a
        # duplicate check asks (a sample in another collection is another
        # sample, not the one this draft duplicates).
        return []
    from . import eln_api
    body = eln_api.search_body(collection_id=collection_id)
    rows = client.search_all(element, body, max_pages=_DUPLICATE_MAX_PAGES)
    out: list = []
    for row in rows:
        if not isinstance(row, dict):
            continue
        carried = _row_smiles(row)
        matched_by = ""
        if carried:
            if any(_same_structure(carried, s) for s in wanted):
                matched_by = "structure"
        else:
            # The entity exposed no SMILES. Compare the formula when BOTH
            # sides have one; a formula is a weaker identity, so the answer
            # says which comparison a chemist is being handed.
            row_formula = str(row.get("sum_formula") or (
                _molecule_of(row) or {}).get("sum_formular") or "").strip()
            if row_formula:
                for smiles in wanted:
                    formula = _formula_of(smiles)
                    if formula and formula == row_formula:
                        matched_by = "formula"
                        break
        if not matched_by:
            continue
        try:
            # The list leaves the amount out.
            row = client.element(element, row.get("id"))
        except eln_api.ClientError:
            pass
        out.append({
            "id": row.get("id"),
            "name": row.get("name") or row.get("short_label"),
            "amount": _amount_of(row),
            "structure": carried or str(row.get("sum_formula") or ""),
            "matched_by": matched_by,
        })
    return out


def _duplicate_refusal(kind: str, found: list) -> dict:
    """The answer to a draft whose structure the collection already holds.

    It is a REFUSAL in the shape the entry point uses (``code`` and
    ``error``), and it files nothing: no approval request is created, so no
    person is asked to approve a copy they did not want. What it carries is
    what the agent needs to put the question to the chemist -- each existing
    element's ``id``, ``name`` and ``amount``, and the two ways forward --
    because the choice between "reuse the one you have" and "make a second
    one" is the chemist's, not the tool's.

    ``allow_duplicate`` is how the second way is taken: the same call with it
    set is filed, and does not look again.
    """
    rows = [{"id": row.get("id"), "name": row.get("name"),
             "amount": row.get("amount") or {"value": None, "unit": None}}
            for row in found]

    def _one(row: dict) -> str:
        amount = row["amount"]
        unit = amount.get("unit") or ""
        quantity = (f"{amount.get('value')} {unit}".strip()
                    if amount.get("value") is not None else "no amount recorded")
        return f"{row['name']!r} (id {row['id']}, {quantity})"

    by_formula = any(row.get("matched_by") == "formula" for row in found)
    return {
        "error": ("this " + str(kind) + " already exists in the target "
                  "collection: " + "; ".join(_one(r) for r in rows)
                  + ". Nothing was filed and nothing was sent. Ask the person "
                  "whether to reuse the existing one or to create a second "
                  "one."),
        "code": "duplicate_found",
        "element": kind,
        "duplicates": rows,
        "matched_by": ("formula" if by_formula else "structure"),
        "note": ("The existing element was matched on its molecular formula, "
                 "which is a weaker identity than the structure itself: "
                 "confirm it is the same compound before reusing it."
                 if by_formula else
                 "The comparison is on the canonical structure, so a "
                 "different spelling of the same molecule was found."),
        "reuse": ("to reuse it, draft nothing: reference the existing sample "
                  "by its id, which is how a reaction links a sample that "
                  "already exists"),
        "create_second": ("to create a second one anyway, repeat this call "
                          "with allow_duplicate set to true"),
    }


def _draft(args: dict, permissions=None, transport=None) -> dict:
    """Create one DRAFT, or file the approval request that would allow it.

    A call that carries a ``scheme`` (the SMILES a model read off a PDF
    page or a scheme picture, with the ``source`` it read them from) is
    checked with RDKit FIRST: parse and sanitise every structure, then
    element and formal-charge balance across the arrow. A failed check
    returns ``code: "scheme_failed"`` with the per-structure verdict and
    files NOTHING -- no approval request, no server call -- because the
    approval a person would sign shows only a name and material counts,
    never a chemical validity verdict, and a structure misread from a
    picture is exactly what that approval must not rubber-stamp. A
    passing check records the verdict and its source in the draft body,
    so what the person approves says which page the structures came from
    and that they were checked.
    """
    element = str(args.get("element") or "").strip()
    scheme = args.get("scheme")
    verdict = None
    if scheme is not None:
        from . import scheme_check
        verdict = scheme_check.check_scheme(
            scheme if isinstance(scheme, dict) else {"products": scheme})
        if not verdict.get("ok"):
            return {"error": scheme_check.summarize(verdict),
                    "code": "scheme_failed",
                    "scheme_check": scheme_check._public(verdict),
                    "note": ("nothing was filed and nothing was sent: a "
                             "structure that RDKit cannot confirm is shown "
                             "as failed, not drafted. Fix the SMILES named "
                             "in reasons (or tell the person which to "
                             "check against the page) and call again.")}
    fields = dict(args.get("fields") or {})
    if not isinstance(fields, dict) or not fields:
        # Accept the flat spelling a model tends to send.
        fields = {k: v for k, v in args.items()
                  if k in ("name", "collection_id", "materials", "body",
                           "description", "observation")}
    # The mismatch check runs BEFORE any client is built: it is a purely
    # local comparison (checked set vs written SMILES), and a refusal that
    # needs no server must not fail first on a missing ELN address.
    if verdict is not None:
        # The passed verdict does NOT ride in the draft body: draft_body
        # refuses that key (it is not a Chemotion field, and a verdict
        # travelling through caller-supplied fields is a forgeable one).
        # It travels to the writer as create_draft's scheme_verdict
        # argument, which only this checked path can set.
        mismatch = _materials_beyond_checked_scheme(fields.get("materials"),
                                                    verdict)
        if mismatch:
            from . import scheme_check
            return {"error": (
                    "the materials carry SMILES the checked scheme does "
                    "not cover: " + ", ".join(repr(s) for s in mismatch)
                    + ". The scheme was checked, but these are not the "
                    "structures that were checked."),
                    "code": "scheme_mismatch",
                    "scheme_check": scheme_check._public(verdict),
                    "note": ("nothing was filed and nothing was sent: the "
                             "check must cover the SMILES actually written, "
                             "not a different set. Add them to the scheme "
                             "argument (or fix the materials) and call "
                             "again.")}
    client = _client(transport)
    collection = args.get("collection")
    if collection not in (None, "") and fields.get("collection_id") is None:
        row = eln_api.resolve_collection(client, str(collection))
        fields["collection_id"] = row.get("id")
    mode = str(getattr(permissions, "mode", "") or "")
    session = str(getattr(permissions, "task_session_id", "") or "")
    # BEFORE anything is filed: does this collection already hold what is
    # about to be drafted? A chemist who asks for benzaldehyde twice wants
    # the sample they already have, not a second copy of it -- and the one
    # thing the approval step cannot repair is a duplicate nobody was told
    # about, because the person approving sees a name and a quantity, not the
    # rest of the collection.
    #
    # Never on the approval-carrying call: that call sends what a person
    # already approved, and a check there could only refuse a draft they
    # signed. It is also skipped when the caller asked to skip it, so a
    # person who chose "create a second one" is not asked again in a loop.
    if (not str(args.get("approval") or "").strip()
            and not args.get("allow_duplicate")):
        kind = str(element or "").strip().lower()
        structures, elements = [], []
        if kind.startswith("sample"):
            # A sample's structure comes from the ``structure`` argument, NOT
            # from ``fields``. ``fields`` is what gets SENT, and the create
            # route's body is a shape a CAPTURE has to establish: adding a
            # ``smiles`` key to it would make every sample draft
            # ``refused_shape_unverified``, i.e. the duplicate check would
            # have broken the write it exists to protect.
            value = args.get("structure") or args.get("smiles")
            if isinstance(value, str) and value.strip():
                structures.append(value.strip())
        elif kind.startswith("reaction"):
            materials = fields.get("materials")
            structures = _material_smiles(materials)
            elements = _ids_in(materials)
        if structures:
            # A reaction's materials are SAMPLES: the structures a reaction
            # references are the samples they are made of, so that is the
            # collection to compare against. A sample draft is compared
            # against samples too -- the same plural either way, named
            # explicitly rather than derived from the element being drafted.
            found = [row for row in
                     _duplicates(client, "samples",
                                 fields.get("collection_id"), structures)
                     # A material that already names an existing sample by id
                     # is being LINKED, as the person asked; reporting it as a
                     # duplicate would refuse the very thing a reuse is.
                     if row.get("id") not in elements]
            if found:
                return _duplicate_refusal(kind, found)
    try:
        return eln_write.create_draft(
            client, element, fields, approval=str(args.get("approval") or ""),
            session=session,
            scheme_verdict=(scheme_check._public(verdict)
                            if verdict is not None else None))
    except eln_write.WriteRefused as exc:
        out = {"error": str(exc), "code": exc.code, "draft": exc.draft,
               "request_id": exc.request_id, "digest": exc.digest}
        if verdict is not None:
            from . import scheme_check
            # The verdict still travels with the ANSWER: the person (and
            # the agent reporting it) sees what was checked and from which
            # page, even though it no longer rides in the sent body.
            out["scheme_check"] = scheme_check._public(verdict)
        if exc.code == "needs_approval":
            # The one place the mode is read, and only to say it decides
            # nothing. A model that reached this in bypassPermissions is
            # told plainly, because "I was allowed to write" is the
            # assumption this tool exists to break.
            out["note"] = (
                f"this is not decided by the permission mode (this call's "
                f"was {mode or 'unset'}), by a prompt, or by a claimed "
                "approval. Only the person's `delfin-agent eln approve "
                f"{exc.request_id}` makes it sendable.")
            out["approve_with"] = f"delfin-agent eln approve {exc.request_id}"
        return out


def _submit(client, plan, args: dict, permissions=None,
            module=None) -> dict:
    """File or send one plan; a refusal keeps its code, id and command.

    ``module`` is the one that built it (default :mod:`eln_work`).
    """
    from . import eln_work
    mode = str(getattr(permissions, "mode", "") or "")
    try:
        return (module or eln_work).submit(
            client, plan, approval=str(args.get("approval") or "").strip(),
            session=str(getattr(permissions, "task_session_id", "") or ""))
    except eln_write.WriteRefused as exc:
        out = {"error": str(exc), "code": exc.code, "draft": exc.draft,
               "request_id": exc.request_id, "digest": exc.digest}
        if exc.code == "needs_approval":
            out["note"] = (
                f"this is not decided by the permission mode (this call's "
                f"was {mode or 'unset'}), by a prompt, or by a claimed "
                "approval. Only the person's `delfin-agent eln approve "
                f"{exc.request_id}` makes it sendable.")
            out["approve_with"] = f"delfin-agent eln approve {exc.request_id}"
        return out


def _change(args: dict, permissions=None, transport=None) -> dict:
    """Everyday work: build the requests, then file or send them.

    A new sample or a material given as SMILES is looked for in the target
    collection first, as :func:`_draft` does, unless the call carries an
    approval or ``allow_duplicate``.
    """
    from . import eln_details, eln_elements, eln_entries, eln_work
    client = _client(transport)
    action = str(args.get("action") or "").strip()
    for module in (eln_entries, eln_details):
        if action in module.ACTIONS:
            return module.change(client, args, permissions)
    module = eln_elements if action in eln_elements.ACTIONS else eln_work
    try:
        if action and action not in (*eln_work.ACTIONS, *eln_elements.ACTIONS):
            raise eln_work.WorkError(
                f"action {action!r} is not one of " + ", ".join((
                    *eln_work.ACTIONS, *eln_entries.ACTIONS,
                    *eln_details.ACTIONS, *eln_elements.ACTIONS)))
        if action in ("create_sample", "create_reaction") and isinstance(
                args.get("fields"), dict):
            # The same reading as inside create_entries: an amount given
            # twice, a formula to check, sup and sub in a text.
            plan = eln_entries.single(client, args)
        else:
            plan = module.build(client, args, _refuse_secret_path)
    except eln_work.WorkError as exc:
        return {"error": f"{exc}. Nothing was filed and nothing was sent.",
                "code": "refused_input"}
    fields = args.get("fields") or {}
    if (plan.action in ("create_sample", "create_reaction")
            and not str(args.get("approval") or "").strip()
            and not args.get("allow_duplicate")):
        if plan.action == "create_sample":
            wanted = [fields["smiles"]] if fields.get("smiles") else []
        else:
            wanted = _material_smiles({
                k: v for k, v in (fields.get("materials") or {}).items()
                # A product is new by nature, and solvents and reagents come
                # in fresh portions; only the starting material is likely to
                # be the bottle that is already in the notebook.
                if k == "starting_materials"})
        found = _duplicates(client, "samples", plan.collection_id, wanted)
        if found:
            return _duplicate_refusal(plan.element, found)
    return _submit(client, plan, args, permissions, module)


def _attach(args: dict, permissions=None, transport=None) -> dict:
    """Attach one file to one element as a new analysis, or file the approval.

    ``path`` is a file on this machine (a lab run's export, a spectrum);
    ``content`` is accepted as an alternative for a caller that already
    holds the bytes. The notebook keeps a file in the dataset of an analysis,
    so the file arrives as one, named after the file.
    """
    from . import eln_work
    path = str(args.get("path") or "").strip()
    content = args.get("content")
    if not path and content is None:
        return {"error": "eln_attach needs a path to a file (or content "
                         "bytes); nothing was read and nothing was sent."}
    if path:
        # Before the read, and with its own code: see _refuse_secret_path.
        refused = _refuse_secret_path(path)
        if refused is not None:
            return refused
    try:
        element_id = int(args.get("element_id"))
    except (TypeError, ValueError):
        return {"error": "eln_attach needs an integer element_id: the file "
                         "must land on an element, and the id is what names "
                         "it.", "code": "bad_element_id"}
    element = str(args.get("element_type") or "").strip().lower()
    element = {"researchplan": "research_plan"}.get(element, element)
    element = element.replace(" ", "_").rstrip("s")
    if element not in eln_work._PLURAL:
        return {"error": "element_type is Sample, Reaction or ResearchPlan",
                "code": "refused_shape"}
    filename = str(args.get("filename") or "").strip()
    try:
        if path:
            files = eln_work.read_files([path], _refuse_secret_path)
        else:
            data = content.encode("utf-8") if isinstance(content, str) \
                else bytes(content)
            if not data:
                raise eln_work.WorkError("an empty file is not a lab record")
            files = [("attachment", data, "")]
    except eln_work.WorkError as exc:
        return {"error": str(exc), "code": "bad_path"}
    files = [(Path(filename).name or files[0][0], *files[0][1:])]
    client = _client(transport)
    try:
        plan = eln_work.add_analysis(client, element, element_id,
                                     {"name": files[0][0]}, files)
    except eln_work.WorkError as exc:
        return {"error": f"{exc}. Nothing was filed and nothing was sent.",
                "code": "refused_input"}
    return _submit(client, plan, args, permissions)


def _files(name: str, args: dict, save: Optional[tuple],
           transport=None) -> dict:
    """``eln_files`` lists; ``eln_download`` alone writes on this machine."""
    from . import eln_files
    action = str(args.get("action") or "").strip().lower()
    saving = action in eln_files.SAVING
    if saving != (name == "eln_download"):
        own = sorted(set(eln_files.ACTIONS) - eln_files.SAVING) \
            if name == "eln_files" else sorted(eln_files.SAVING)
        return {"error": f"{name} takes action {', '.join(own)}. Nothing was "
                         "saved.", "code": "refused_input"}
    if saving and save is None:
        return {"error": "a file is saved by the agent's own process, whose "
                         "write rules decide where. This server only lists "
                         "files. Nothing was saved.",
                "code": "refused_no_workspace"}
    workspace, gate = save if saving else (None, None)
    return eln_files.run(_client(transport), args, workspace=workspace,
                         gate=gate)


def _approve(args: dict, transport=None) -> dict:
    """Refused: approving is the person's command, never an agent's tool."""
    return {
        "error": ("approving an ELN write is a person's action, through "
                  "`delfin-agent eln approve <id>` in their own terminal; no "
                  "tool call can do it, and this process cannot be made to"),
        "code": "refused_person_only",
        "person_command": "delfin-agent eln approve <id>",
    }


# ---------------------------------------------------------------------------
# The entry point the executor already dispatches to
# ---------------------------------------------------------------------------

def execute(name: str, arguments: dict, permissions=None, *,
            save: Optional[tuple] = None) -> str:
    """Run one ELN tool. Returns a JSON string, never raises.

    ``transport`` (a test's fake server) is taken from ``arguments`` ONLY
    when it is a callable -- an in-process function, not something a model
    can send over the wire. That is deliberate: it keeps the fake server
    out of the product's surface while letting a test drive the real entry
    point instead of the helper.

    ``save`` is ``(workspace, gate)`` of the session for ``eln_download``: a
    parameter and never an argument, so no caller over the wire can name it.
    """
    args = arguments if isinstance(arguments, dict) else {}
    transport = args.pop("_transport", None)
    if not callable(transport):
        transport = None
    try:
        if name in ("eln_find", "eln_read", "eln_pending"):
            fn = {"eln_find": _find, "eln_read": _read,
                  "eln_pending": _pending}[name]
            return _dump(fn(args, transport=transport))
        if name == "eln_search":
            from . import eln_search
            return _dump(eln_search.run(_client(transport), args))
        if name in ("eln_files", "eln_download"):
            return _dump(_files(name, args, save, transport))
        if name == "eln_draft":
            return _dump(_draft(args, permissions=permissions,
                                transport=transport))
        if name == "eln_change":
            return _dump(_change(args, permissions=permissions,
                                 transport=transport))
        if name == "eln_attach":
            return _dump(_attach(args, permissions=permissions,
                                 transport=transport))
        if name == "eln_send":
            # The agent's dispatch turns this into the stored call before it
            # gets here (api_client.execute_mcp_call). A server used without
            # that dispatch keeps no copy of a call.
            rid = str(args.get("approval") or "").strip()
            return _dump({"error": "no copy of the approved call is kept "
                                   "here; repeat that call unchanged with "
                                   f"approval={rid!r}. Nothing was sent.",
                          "code": "refused_no_copy", "request_id": rid})
        if name == "eln_approve":
            return _dump(_approve(args))
    except eln_api.ClientError as exc:
        return _dump({"error": str(exc), "status": exc.status,
                      "detail": exc.detail, "route": exc.route})
    except eln_write.WriteRefused as exc:
        return _dump({"error": str(exc), "code": exc.code,
                      "request_id": exc.request_id})
    except Exception as exc:                            # noqa: BLE001
        return _dump({"error": f"{type(exc).__name__}: {exc}"})
    return _dump({"error": f"unknown ELN tool {name!r}"})

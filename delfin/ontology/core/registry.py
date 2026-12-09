"""The one registry a domain declares itself to, and the JSON Schema it derives.

A domain pack says four things: these are my CLASSES, these are my PROPERTY
KINDS (with the unit a kind is measured in), these are the RULES that apply to
my kinds, and this is how my vocabulary maps to the standards I recognise.
:class:`Registry` holds those four and does three jobs with them:

1. **Class registration.** :meth:`Registry.register_class` takes a dataclass and a
   kind name and derives that class's JSON Schema from the dataclass's own
   fields -- so a field added to a class changes its schema without a second
   place to edit, and a schema cannot drift from the type it describes.
2. **Enumeration.** :meth:`Registry.classes`, :meth:`Registry.rules_for`,
   :meth:`Registry.property_kinds` -- so the result gate (step 3) can ask
   "which rules apply to a property of kind X?" without a table of its
   own.
3. **JSON round trip.** :meth:`Registry.to_json` / :meth:`Registry.from_json`
   on the records a domain stores, keyed by class, so a report can be a JSON
   file rather than a pickle.

Nothing here names a domain. A registry is constructed by a domain pack and
handed the pack's own classes, kinds and rules; the core only knows the
mechanisms. ``tests/test_the_ontology_core_admits_a_second_domain.py`` builds a
second, non-chemical pack (``_materials_domain.py`` beside it: its own units, an
identifier scheme, a class, property kinds and a rule) through the public API
alone, so a change to core that a new domain needed would be caught there.

Derivation is deliberately a SUBSET of JSON Schema
=================================================
Only what the dataclass fields can actually state: ``object``/``string``/
``number``/``integer``/``boolean``/``array``, ``required``, ``properties``,
``enum``, ``items``, ``$ref`` for a registered class. A key the derivation
cannot express is not emitted. The output is validated by
``delfin.agent.structured_output.validate_json_schema``, which supports the
same subset, so what is generated is what can be checked -- a schema with
keywords no validator enforces would look stricter than it is.
"""

from __future__ import annotations

from dataclasses import MISSING, dataclass, field, fields, is_dataclass
import types
from typing import Any, Dict, Tuple, Union, get_type_hints

from . import identifier as identifier_mod
from . import rules as rules_mod
from . import units
from .quantity import quantity_schema, Quantity as _Quantity


@dataclass(frozen=True)
class PropertyKind:
    """A kind of property a domain produces: its name, dimension and unit.

    ``unit`` is the unit the kind is stated in when nothing says otherwise.
    It is not a default for a missing unit -- a :class:`Quantity` always
    carries one -- but the unit a rule compares in, and what a report prints.

    ``dimension`` is derived from ``unit`` rather than declared: two sources
    that disagree about a kind's dimension would otherwise both be right.
    """

    name: str
    unit: str
    description: str = ""
    #: The external vocabulary this kind maps to, e.g. ("CHEMINF", "0003021").
    external: Tuple[str, str] = ()

    def __post_init__(self) -> None:
        object.__setattr__(self, "unit", units.canonical(self.unit))
        # Raises on an unknown unit here, where it is a declaration, instead
        # of at the first property of this kind.
        units.dimension(self.unit)

    @property
    def dimension(self) -> str:
        """The physical dimension of this kind, taken from its unit."""
        return units.dimension(self.unit)


@dataclass(frozen=True)
class VocabularyMapping:
    """One term's mapping to an external vocabulary.

    The draft's section 6: the identity standards a domain registers, its
    own term vocabulary, UCUM for units, PROV for provenance. A
    mapping is recorded, not enforced -- DELFIN builds no RDF -- so that an
    export (step 5) has a table to read and a reviewer can check that the
    claim about a standard is the standard's own term.
    """

    local: str
    vocabulary: str
    term: str
    note: str = ""


@dataclass
class Registry:
    """The classes, property kinds, rules and vocabulary mappings of one domain."""

    name: str
    #: class kind name -> (dataclass type, schema)
    _classes: Dict[str, Tuple[type, dict]] = field(default_factory=dict, repr=False)
    _kinds: Dict[str, PropertyKind] = field(default_factory=dict, repr=False)
    _rules: Dict[str, rules_mod.Rule] = field(default_factory=dict, repr=False)
    _mappings: Dict[str, VocabularyMapping] = field(default_factory=dict, repr=False)

    def _refuse_if_sealed(self, what: str) -> None:
        """Refuse a registration after :meth:`seal`.

        Sealing publishes the schemas; a later registration would be in the
        enumeration and out of every schema -- the half-registered state
        ``seal`` exists to make impossible.
        """
        if self._sealed:
            raise RuntimeError(
                f"{self.name}: cannot register {what} after the registry is "
                "sealed; register everything, then seal once")

    # -- registration -------------------------------------------------------

    def register_class(self, kind: str, cls: type) -> type:
        """Register ``cls`` under ``kind`` and derive its schema from its fields.

        ``cls`` must be a dataclass. Registering one kind twice is refused:
        two classes answering one kind name make :meth:`schema` ambiguous,
        and the ambiguity would surface as a wrong schema rather than an
        error.
        """
        self._refuse_if_sealed(f"the class {kind!r}")
        if kind in self._classes:
            raise ValueError(f"{self.name}: kind {kind!r} is already registered")
        if not is_dataclass(cls):
            raise TypeError(f"{self.name}: {kind} must be a dataclass, not {cls!r}")
        self._classes[kind] = (cls, {})       # schema filled below, after all
        return cls

    def register_kind(self, kind: PropertyKind) -> PropertyKind:
        """Register one property kind; a duplicate name is refused."""
        self._refuse_if_sealed(f"the property kind {kind.name!r}")
        if kind.name in self._kinds:
            raise ValueError(
                f"{self.name}: property kind {kind.name!r} is already registered")
        self._kinds[kind.name] = kind
        return kind

    def register_rule(self, rule: rules_mod.Rule) -> rules_mod.Rule:
        """Register one rule; a duplicate name is refused, a bad target is not
        (a rule may name a kind registered later)."""
        self._refuse_if_sealed(f"the rule {rule.name!r}")
        if rule.name in self._rules:
            raise ValueError(f"{self.name}: rule {rule.name!r} is already registered")
        self._rules[rule.name] = rule
        return rule

    def register_mapping(self, mapping: VocabularyMapping) -> VocabularyMapping:
        """Register one term's mapping; the key is ``"<vocabulary>:<term>"``."""
        self._refuse_if_sealed(f"the mapping {mapping.term!r}")
        key = f"{mapping.vocabulary}:{mapping.term}"
        if key in self._mappings:
            raise ValueError(f"{self.name}: mapping {key!r} is already registered")
        self._mappings[key] = mapping
        return mapping

    def register_unit(self, unit: units.UnitDef) -> units.UnitDef:
        """Register a unit code this domain needs into the core's one table.

        The registry keeps no table of its own -- two would disagree the first
        time one was updated -- so this delegates to
        :func:`delfin.ontology.core.units.register_unit`."""
        self._refuse_if_sealed(f"the unit {unit.code!r}")
        return units.register_unit(unit)

    def register_identifier_scheme(
            self, scheme: identifier_mod.IdentifierScheme
    ) -> identifier_mod.IdentifierScheme:
        """Register an identifier scheme this domain needs; delegates to
        :func:`delfin.ontology.core.identifier.register_scheme`, one table."""
        self._refuse_if_sealed(f"the identifier scheme {scheme.name!r}")
        return identifier_mod.register_scheme(scheme)

    def seal(self) -> "Registry":
        """Derive every registered class's schema and check rule targets.

        Runs after a domain has registered everything, because a class's
        schema references other registered classes by name and a rule may
        name a kind declared after it. Sealing twice is refused: a schema
        derived against a half-registered registry is the defect this exists
        to prevent, and re-sealing would hide that it happened. Every
        ``register_*`` refuses to run after this, for the same reason.
        """
        if self._sealed:
            raise RuntimeError(f"{self.name}: the registry is already sealed")
        for kind, (cls, _) in self._classes.items():
            self._classes[kind] = (cls, self._schema_for(kind, cls))
        unknown = sorted({r.applies_to for r in self._rules.values()}
                         - set(self._classes) - set(self._kinds))
        if unknown:
            raise ValueError(
                f"{self.name}: rules name kinds that are registered neither as "
                f"a class nor as a property kind: {', '.join(unknown)}")
        self._sealed = True
        return self

    _sealed: bool = field(default=False, init=False, repr=False)

    # -- enumeration --------------------------------------------------------

    @property
    def classes(self) -> Dict[str, type]:
        """Every registered class, keyed by kind name."""
        return {k: cls for k, (cls, _) in self._classes.items()}

    @property
    def property_kinds(self) -> Dict[str, PropertyKind]:
        """Every registered property kind, keyed by name."""
        return dict(self._kinds)

    @property
    def rules(self) -> Dict[str, rules_mod.Rule]:
        """Every registered rule, keyed by name."""
        return dict(self._rules)

    @property
    def mappings(self) -> Dict[str, VocabularyMapping]:
        """Every vocabulary mapping, keyed by ``"<vocabulary>:<term>"``."""
        return dict(self._mappings)

    def rules_for(self, kind: str) -> Tuple[rules_mod.Rule, ...]:
        """Every rule whose ``applies_to`` is ``kind``, in registration order.

        Both a class kind and a property kind are accepted: the result gate
        asks about the properties of an entity and about the entity itself.
        """
        return tuple(r for r in self._rules.values() if r.applies_to == kind)

    def class_for(self, kind: str) -> type:
        """The registered dataclass for ``kind``; ``KeyError`` when absent."""
        try:
            return self._classes[kind][0]
        except KeyError:
            raise KeyError(
                f"{self.name}: no class registered as {kind!r}; "
                f"known: {', '.join(sorted(self._classes))}") from None

    # -- schema -------------------------------------------------------------

    def schema(self, kind: str) -> dict:
        """The JSON Schema of the class registered as ``kind``."""
        try:
            schema = self._classes[kind][1]
        except KeyError:
            raise KeyError(
                f"{self.name}: no class registered as {kind!r}") from None
        if not schema:
            raise RuntimeError(
                f"{self.name}: {kind!r} was registered but the registry is not "
                "sealed, so it has no schema yet; call seal()")
        return schema

    def schemas(self) -> dict:
        """The whole schema DOCUMENT: every class and Quantity under ``$defs``.

        One document, because a ``$ref`` pointing at ``#/$defs/<kind>`` is only
        resolvable inside the document that carries those ``$defs``. The
        earlier shape returned the classes alone and emitted no ``$defs``, so
        every reference in it was dangling -- and a validator skips a reference
        it cannot resolve, which means the nested object went unvalidated while
        the schema still read as a description of it.
        """
        defs: Dict[str, Any] = {"Quantity": quantity_schema()}
        for kind in sorted(self._classes):
            defs[kind] = self.schema(kind)
        document: Dict[str, Any] = {
            "$schema": "https://json-schema.org/draft/2020-12/schema",
            "title": f"{self.name} ontology",
            "$defs": defs,
        }
        if self._classes:
            # The document's own entry point. Every class stays reachable
            # through $defs, so naming one here does not hide the others.
            document["anyOf"] = [{"$ref": f"#/$defs/{kind}"}
                                 for kind in sorted(self._classes)]
        return document

    def _schema_for(self, kind: str, cls: type) -> dict:
        """Derive one class's schema from its dataclass fields."""
        hints = get_type_hints(cls)
        props: Dict[str, Any] = {}
        required: list[str] = []
        for f in fields(cls):
            props[f.name] = self._field_schema(hints.get(f.name, f.type))
            if f.default is MISSING and f.default_factory is MISSING:
                required.append(f.name)
        schema: Dict[str, Any] = {
            "type": "object",
            "title": kind,
            "properties": props,
        }
        if required:
            schema["required"] = required
        return schema

    def _field_schema(self, annotation: Any) -> dict:
        """The schema of one annotation, over the supported subset."""
        origin = getattr(annotation, "__origin__", None)
        args = getattr(annotation, "__args__", ())

        # ``X | None`` and ``Optional[X]`` both arrive here as a union. The
        # field may then be null, so "null" joins its type list -- reading the
        # union by its origin, never by the spelling of a type's name.
        if origin is Union or origin is getattr(types, "UnionType", None):
            non_none = [a for a in args if a is not type(None)]
            if len(non_none) == 1:
                inner = dict(self._field_schema(non_none[0]))
                existing = inner.get("type")
                if isinstance(existing, str):
                    inner["type"] = [existing, "null"]
                elif isinstance(existing, list):
                    inner["type"] = existing + ["null"]
                else:
                    # A ``$ref`` has no sibling type to extend; JSON Schema
                    # allows a list of types at the same level instead.
                    inner = {"anyOf": [inner, {"type": "null"}]}
                return inner
            return {"anyOf": [self._field_schema(a) for a in args]}

        if origin in (tuple, Tuple, list):
            if args:
                return {"type": "array",
                        "items": self._field_schema(args[0])}
            return {"type": "array"}

        if annotation is str:
            return {"type": "string"}
        if annotation is bool:
            return {"type": "boolean"}
        if annotation is int:
            return {"type": "integer"}
        if annotation is float:
            return {"type": "number"}
        if annotation is type(None):
            return {"type": "null"}

        # A Quantity, either by identity or by the annotation's own name.
        name = getattr(annotation, "__name__", str(annotation))
        if name == "Quantity":
            # A reference, not a copy: `schemas()` emits the `$defs` this
            # points at, so the Quantity is described once.
            return {"$ref": "#/$defs/Quantity"}
        if name in self._classes:
            return {"$ref": f"#/$defs/{name}"}
        if name in _PRIMITIVE_BY_NAME:
            return {"type": _PRIMITIVE_BY_NAME[name]}
        # An unresolvable annotation is described, not guessed at: emitting
        # "string" for a class we cannot resolve would validate the wrong
        # thing silently.
        return {"description": f"unresolved annotation {name!r}"}

    # -- JSON round trip ----------------------------------------------------

    def to_json(self, kind: str, record: Any) -> dict:
        """A registered record as a JSON-ready dict.

        Dataclasses are walked field by field; a :class:`Quantity` becomes its
        own JSON form; a nested registered class is recursed into. A field
        type the walk cannot express raises rather than being dropped -- a
        record that loses a field in JSON is a record that says less.
        """
        if not isinstance(record, self.class_for(kind)):
            raise TypeError(
                f"{self.name}: expected a {kind}, got {type(record).__name__}")
        out: Dict[str, Any] = {}
        for f in fields(record):
            value = getattr(record, f.name)
            out[f.name] = self._json_value(value, f.name)
        return out

    @classmethod
    def from_json(cls, registry: "Registry", kind: str, data: dict) -> Any:
        """Rebuild a record of ``kind`` from :meth:`to_json`'s output."""
        target = registry.class_for(kind)
        kwargs = {}
        hints = get_type_hints(target)
        for f in fields(target):
            if f.name not in data:
                continue
            kwargs[f.name] = registry._from_json_value(
                hints.get(f.name, f.type), data[f.name])
        return target(**kwargs)

    def _json_value(self, value: Any, where: str) -> Any:
        if isinstance(value, _Quantity):
            return value.to_json()
        if is_dataclass(value) and not isinstance(value, type):
            return {f.name: self._json_value(getattr(value, f.name), f.name)
                    for f in fields(value)}
        if isinstance(value, (list, tuple)):
            return [self._json_value(v, where) for v in value]
        if isinstance(value, dict):
            return {str(k): self._json_value(v, where) for k, v in value.items()}
        if value is None or isinstance(value, (str, int, float, bool)):
            return value
        raise TypeError(
            f"{self.name}: field {where!r} holds {type(value).__name__}, which "
            "has no JSON form here; give it one rather than losing it")

    def _from_json_value(self, annotation: Any, data: Any) -> Any:
        if data is None:
            return None
        origin = getattr(annotation, "__origin__", None)
        args = getattr(annotation, "__args__", ())

        # A union (``Optional[X]`` included) is rebuilt as its one non-None
        # member: JSON has no type tag, so the field's declared type is the
        # only thing that can say which member a value belongs to.
        if origin is Union or origin is getattr(types, "UnionType", None):
            non_none = [a for a in args if a is not type(None)]
            if len(non_none) == 1:
                return self._from_json_value(non_none[0], data)
            return data

        # A field declared ``Tuple[...]`` must come back a TUPLE. JSON has only
        # arrays, so a round trip that returned a list made every record with a
        # tuple field unequal to itself -- a silent identity break, measured on
        # this registry before this line existed.
        if origin in (tuple, Tuple) and isinstance(data, list):
            inner = args[0] if args else None
            items = ([self._from_json_value(inner, v) for v in data]
                     if inner is not None else list(data))
            return tuple(items)
        if origin is list and isinstance(data, list):
            inner = args[0] if args else None
            return ([self._from_json_value(inner, v) for v in data]
                    if inner is not None else list(data))

        name = getattr(annotation, "__name__", str(annotation))
        if name == "Quantity" and isinstance(data, dict):
            return _Quantity.from_json(data)
        if isinstance(data, dict) and name in self._classes:
            return Registry.from_json(self, name, data)
        return data


_PRIMITIVE_BY_NAME = {"str": "string", "bool": "boolean",
                      "int": "integer", "float": "number"}

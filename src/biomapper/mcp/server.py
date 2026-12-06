"""The BioMapper MCP server: lifespan, shared state, and tool registration.

One process holds two :class:`~biomapper.client.BioMapperClient` instances (a 35 s interactive
client and a 300 s job client, since a client fixes its timeout at construction) behind ONE
:class:`~biomapper.mcp.gate.RequestGate`. The one-in-flight invariant comes from the gate, not
from sharing a client.

The lifespan never blocks MCP ``initialize`` on the network: pin collection (``/health`` on the
API and on Kestrel) runs as a background task, and tools report ``pins_status: pending`` until it
lands.
"""

from __future__ import annotations

import logging
import sys
from collections.abc import AsyncIterator, Awaitable, Callable
from contextlib import asynccontextmanager
from dataclasses import dataclass, field
from pathlib import Path
from typing import Annotated, Any, Literal, TypeVar

import anyio
import httpx
from mcp.server.mcpserver import Context, ListRoots, MCPServer, Resolve
from mcp.server.mcpserver.exceptions import ToolError
from mcp.types import ListRootsResult
from pydantic import BaseModel, ConfigDict, Field

from biomapper._pins import KESTREL_LABEL, kg_build_label
from biomapper._provenance import fetch_kg_build_info
from biomapper._version import resolve_version
from biomapper.client import BioMapperClient
from biomapper.exceptions import BioMapperError
from biomapper.mcp import candidates as cands
from biomapper.mcp import judgments as judg
from biomapper.mcp import review_entries as rev
from biomapper.mcp import tools
from biomapper.mcp import triage as tri
from biomapper.mcp._storage import utc
from biomapper.mcp.config import ServerConfig
from biomapper.mcp.gate import (
    CandidateBudget,
    CandidateBudgetExhausted,
    GateBusy,
    LoopGuard,
    LoopGuardTripped,
    RequestGate,
)
from biomapper.mcp.harmonize_jobs import CohortSpec
from biomapper.mcp.jobs import (
    HarmonizeJob,
    HarmonizeStatus,
    JobError,
    JobManager,
    JobStatus,
    JobStatusBase,
    JobStatusList,
    probe_pins,
    roots_from_uris,
)
from biomapper.mcp.references import (
    CandidateSet,
    RefError,
    RefRecord,
    RefSource,
    RefStore,
    parse_ref,
)
from biomapper.models import MappingResult

logger = logging.getLogger("biomapper.mcp")

T = TypeVar("T")

AnnotationMode = Literal["missing", "all", "none"]


@dataclass
class AppState:
    """Everything the tools share for the life of one server process (one MCP session)."""

    config: ServerConfig
    interactive: BioMapperClient
    job_client: BioMapperClient
    gate: RequestGate
    guard: LoopGuard
    jobs: JobManager
    refs: RefStore
    candidate_budget: CandidateBudget
    pins: dict[str, Any] | None = None
    pins_ready: anyio.Event = field(default_factory=anyio.Event)

    def provenance(self) -> tools.Provenance:
        return tools.build_provenance(
            pins=self.pins, base_url=self.config.base_url, kestrel_url=self.config.kestrel_url
        )

    async def load_pins(self) -> None:
        try:
            # The API probe waits for the shared gate like any request, so it never overlaps a
            # mapping call. It runs as a background task, so initialize never waits on it.
            self.pins = await probe_pins(self.config, self.gate)
        finally:
            self.pins_ready.set()


class BatchEntity(BaseModel):
    name: str
    identifiers: dict[str, str] = Field(default_factory=dict)


class ServerInfo(BaseModel):
    server_version: str
    provenance: tools.Provenance
    batch_cap: int
    loop_limit: int
    loop_window_s: float
    allowed_roots: list[str]


def _state(ctx: Context[Any, Any]) -> AppState:
    state = ctx.request_context.lifespan_context
    assert isinstance(state, AppState)
    return state


def _shape_and_flag(
    state: AppState,
    result: MappingResult,
    *,
    source: RefSource,
    entity_type: str,
    identifiers: dict[str, str],
    annotation_mode: str,
) -> tools.EntityResult:
    """Shape one result; a weak row gets ``weak: true`` and, if it can be stored, a ``ref``.

    Failing to store a ref never fails or alters the mapping itself.
    """
    shaped = tools.shape_result(result)
    trigger = tools.weak_trigger(result, entity_type)
    if trigger is None:
        return shaped
    shaped.weak = True
    try:
        record = state.refs.issue(
            source=source,
            query={"name": result.query_name, "entity_type": entity_type,
                   "identifiers": identifiers, "annotation_mode": annotation_mode},
            result=result,
            weak_trigger=trigger,
            kg_build=state.provenance().kg_build,
        )
    except OSError:
        logger.warning("could not store a ref for a weak row", exc_info=True)
        return shaped
    shaped.ref = record.ref_id
    return shaped


def _want_roots(ctx: Context[Any, Any]) -> ListRoots | ListRootsResult:
    """Ask the client for its roots only when it advertises them; otherwise none."""
    caps = ctx.client_capabilities
    if caps is None or caps.roots is None:
        return ListRootsResult(roots=[])
    return ListRoots()


ClientRoots = Annotated[ListRootsResult, Resolve(_want_roots)]


async def _gated(
    state: AppState, call: Callable[[], Awaitable[T]], *, count: bool
) -> T:
    """Run one interactive request: loop guard, gate (with budget), and a wall-clock deadline.

    The deadline covers the gate wait too, because httpx timeouts are per phase and a slow
    response could otherwise outlive Claude Desktop's ~60 s cancel.
    """
    token: float | None = None
    if count:
        try:
            token = state.guard.record()
        except LoopGuardTripped as exc:
            raise ToolError(str(exc)) from None
    try:
        with anyio.fail_after(state.config.tool_deadline_s):
            async with state.gate.hold(wait_budget_s=state.config.gate_wait_s):
                return await call()
    except GateBusy as exc:
        if token is not None:
            state.guard.release(token)
        raise ToolError(str(exc)) from None
    except TimeoutError:
        raise ToolError(
            f"BioMapper did not answer within {state.config.tool_deadline_s:g} s; prod is slow "
            "right now. For more than one or two entities, write them to a TSV/CSV and use "
            "map_file, which runs as a background job and waits as long as prod needs."
        ) from None
    except BioMapperError as exc:
        raise ToolError(tools.explain_client_error(exc)) from None


Outcome = tuple[T | None, str | None]


async def _gated_partial(
    state: AppState,
    calls: list[Callable[[], Awaitable[T]]],
    *,
    on_attempt: Callable[[], None],
    deadline_s: float | None = None,
) -> list[Outcome[T]]:
    """Run several requests under ONE wall-clock deadline, one gate hold each, never all-or-nothing.

    Unlike :func:`_gated`, a failure is a per-call reason, not a ToolError: ``deadline`` for every
    call the deadline cut off (including one in flight), ``busy`` when the gate stayed held (by a
    job chunk) past ``gate_wait_s``, and otherwise the HTTP or transport class of the failure.
    ``on_attempt`` runs as each call starts, which is when it is charged. ``deadline_s`` defaults
    to the tool deadline; callers that spend part of that budget elsewhere pass what is left.
    """
    outcomes: list[Outcome[T]] = [(None, "deadline")] * len(calls)
    limit = state.config.tool_deadline_s if deadline_s is None else max(0.0, deadline_s)
    with anyio.move_on_after(limit):
        for index, call in enumerate(calls):
            on_attempt()
            try:
                async with state.gate.hold(wait_budget_s=state.config.gate_wait_s):
                    outcomes[index] = (await call(), None)
            except GateBusy:
                outcomes[index] = (None, "busy")
            except (BioMapperError, httpx.HTTPError, OSError) as exc:
                outcomes[index] = (None, cands.reason_for_exception(exc))
    return outcomes


def _load_ref(state: AppState, ref: str, roots: list[Path]) -> RefRecord:
    """Load a ref the session may use: interactive by home+uid, a job ref by the job's folders."""
    try:
        record = state.refs.load(ref)
    except RefError as exc:
        raise ToolError(str(exc)) from None
    if record.source == "job":
        job = state.jobs._load(record.job_id or "")
        if job is None:
            raise ToolError(f"Reference {ref!r} belongs to a job that no longer exists.")
        if not state.jobs._within(job, state.jobs.allowed_roots(roots)):
            raise ToolError(
                f"Reference {ref!r} belongs to a job whose files are outside the folders allowed "
                "in this session."
            )
    return record


FINISHED = ("complete", "partial")


def _review_index(
    state: AppState, job_id: str, roots: list[Path]
) -> tuple[HarmonizeJob, rev.EntryIndex]:
    """A finished harmonize job the session may read, and its review index."""
    try:
        job = state.jobs._require_job(job_id)
    except JobError as exc:
        raise ToolError(str(exc)) from None
    if not state.jobs._within(job, state.jobs.allowed_roots(roots)):
        raise ToolError(
            f"Job {job_id!r} reads or writes files outside the folders allowed in this session."
        )
    if not isinstance(job, HarmonizeJob):
        raise ToolError(
            f"Job {job_id} is a map_file job: its weak rows are in <output>.weak.tsv, with a "
            "ref each for get_candidates. Review items belong to harmonize jobs."
        )
    if job.state not in FINISHED:
        raise ToolError(
            f"Job {job_id} is {job.state} (stage {job.stage}); its review items are available "
            "once it is complete. Poll job_status."
        )
    index = rev.EntryStore(state.config.home).load(job_id)
    if index is None:
        raise ToolError(f"Job {job_id} has no readable review list.")
    return job, index


def _load_link(
    state: AppState, ref: str, roots: list[Path]
) -> tuple[HarmonizeJob, rev.EntryIndex, rev.ReviewEntry]:
    """A link review item by reference: format first, then the job's roots, then the record."""
    try:
        kind, job_id = parse_ref(ref)
    except RefError as exc:
        raise ToolError(str(exc)) from None
    assert kind == "link" and job_id is not None
    if state.jobs._load(job_id) is None:
        raise ToolError(f"No review item {ref!r} (its job no longer exists).")
    job, index = _review_index(state, job_id, roots)
    entry = index.find(ref)
    if entry is None or entry.kind != "link":
        raise ToolError(f"No review item {ref!r} in job {job_id}.")
    return job, index, entry


def _triage_job(
    state: AppState, job_id: str, roots: list[Path]
) -> tuple[Any, list[tri.TriageItem]]:
    """A finished job the session may triage, and the review items triage covers."""
    try:
        job = state.jobs._require_job(job_id)
    except JobError as exc:
        raise ToolError(str(exc)) from None
    if not state.jobs._within(job, state.jobs.allowed_roots(roots)):
        raise ToolError(
            f"Job {job_id!r} reads or writes files outside the folders allowed in this session."
        )
    items = state.jobs.triage_items(job)
    if items is None:
        raise ToolError(
            f"Job {job_id} is {job.state}; its review items can be triaged once it is "
            "complete. Poll job_status."
        )
    return job, items


def _triage_counts(state: AppState, job_id: str | None) -> tri.TriageCounts | None:
    """Triage counts of a finished job, for a tool result; ``None`` when there is no such job."""
    job = state.jobs._load(job_id or "")
    return state.jobs.triage_counts(job) if job is not None else None


def _suggestion_of(state: AppState) -> Callable[[rev.ReviewEntry], str | None]:
    return judg.suggestion_lookup(state.refs, wall_clock=state.config.wall_clock)


def _captured(state: AppState, record: RefRecord, n: int) -> cands.RefCandidates | None:
    """Candidates the harmonize job captured for ``record``, when they answer this call.

    A ref superseded by a run mismatch at capture is followed to its replacement. ``None`` means
    fetch as usual (a map_file or interactive ref, nothing usable captured, or more candidates
    asked for than were captured).
    """
    if record.source != "job" or not isinstance(
        state.jobs._load(record.job_id or ""), HarmonizeJob
    ):
        return None
    final = record
    for _ in range(5):
        if not final.superseded_by:
            break
        try:
            final = state.refs.load(final.superseded_by)
        except RefError:
            return None
    stored = final.candidates
    if stored is None or stored.status not in ("present", "none_searched") or stored.n < n:
        return None
    return cands.RefCandidates(
        ref=final.ref_id,
        query_name=cands.sanitize(final.query.name),
        weak_trigger=final.weak_trigger,
        engine_choice=final.engine_choice,
        certificate_state=final.engine.certificate_state,
        status=stored.status,
        reason=stored.reason,
        n=n,
        candidates=stored.items[:n],
        captured_utc=stored.fetched_utc,
        followed_from=record.ref_id if final.ref_id != record.ref_id else None,
    )


async def _await_pins(state: AppState, limit_s: float = 5.0) -> None:
    with anyio.move_on_after(limit_s):
        await state.pins_ready.wait()


def build_server(config: ServerConfig | None = None) -> MCPServer[AppState]:
    """Build the server. ``config=None`` reads the environment at lifespan start."""

    @asynccontextmanager
    async def lifespan(app: MCPServer[AppState]) -> AsyncIterator[AppState]:
        cfg = config or ServerConfig.from_env()
        key_kwargs: dict[str, Any] = (
            {"api_key": cfg.api_key} if cfg.api_key else {"anonymous": True}
        )
        gate = RequestGate()
        async with (
            BioMapperClient(
                base_url=cfg.base_url, timeout=cfg.interactive_timeout_s, **key_kwargs
            ) as interactive,
            BioMapperClient(base_url=cfg.base_url, timeout=cfg.job_timeout_s, **key_kwargs) as jc,
        ):
            refs = RefStore(cfg.home, wall_clock=cfg.wall_clock, ttl_s=cfg.ref_ttl_s)
            jobs = JobManager(cfg, gate=gate, client=jc, refs=refs)
            try:
                async with anyio.create_task_group() as tg:
                    state = AppState(
                        config=cfg,
                        interactive=interactive,
                        job_client=jc,
                        gate=gate,
                        guard=LoopGuard(cfg.loop_limit, cfg.loop_window_s, clock=cfg.monotonic),
                        jobs=jobs,
                        refs=refs,
                        candidate_budget=CandidateBudget(
                            cfg.candidate_budget, cfg.candidate_window_s, clock=cfg.monotonic
                        ),
                    )
                    tg.start_soon(state.load_pins)
                    tg.start_soon(jobs.run_worker)
                    tg.start_soon(jobs.auto_resume, roots_from_uris([]))
                    try:
                        yield state
                    finally:
                        # A harmonize job runs a synchronous function on a worker thread. The
                        # cancel reaches it at its next bridge call, and the task group does
                        # not exit until that thread has, so it cannot outlive the server
                        # holding a saved-mapping store's lock.
                        jobs.begin_shutdown()
                        tg.cancel_scope.cancel()
            finally:
                # Job locks go last, after the worker (and its thread) are gone.
                jobs.close()

    server: MCPServer[AppState] = MCPServer(
        "biomapper",
        title="BioMapper entity resolution",
        instructions=tools.SERVER_INSTRUCTIONS,
        version=resolve_version(),
        website_url="https://github.com/Phenome-Health/biomapper",
        lifespan=lifespan,
    )

    # ------------------------------------------------------------------
    # Discovery (gated, not counted by the loop guard)
    # ------------------------------------------------------------------

    @server.tool(description=tools.DISCOVERY_DESCRIPTIONS["list_entity_types"])
    async def list_entity_types(ctx: Context[AppState, Any]) -> tools.EntityTypesResult:
        state = _state(ctx)
        items = await _gated(state, state.interactive.list_entity_types, count=False)
        return tools.EntityTypesResult(entity_types=[
            tools.EntityTypeEntry(type=i.type, aliases=i.aliases,
                                  default_prefixes=i.default_prefixes)
            for i in items
        ])

    @server.tool(description=tools.DISCOVERY_DESCRIPTIONS["list_vocabularies"])
    async def list_vocabularies(ctx: Context[AppState, Any]) -> tools.VocabulariesResult:
        state = _state(ctx)
        items = await _gated(state, state.interactive.list_vocabularies, count=False)
        return tools.VocabulariesResult(vocabularies=[
            tools.VocabularyEntry(prefix=v.prefix, aliases=v.aliases) for v in items
        ])

    @server.tool(description=tools.DISCOVERY_DESCRIPTIONS["list_annotators"])
    async def list_annotators(ctx: Context[AppState, Any]) -> tools.AnnotatorsResult:
        state = _state(ctx)
        items = await _gated(state, state.interactive.list_annotators, count=False)
        return tools.AnnotatorsResult(annotators=[
            tools.AnnotatorEntry(slug=a.slug, name=a.name, description=a.description)
            for a in items
        ])

    @server.tool(
        description="Server version, KG provenance (pending until the startup probe lands), "
        "limits, and the folders map_file may read. Makes no request to BioMapper."
    )
    async def server_info(ctx: Context[AppState, Any], roots: ClientRoots) -> ServerInfo:
        state = _state(ctx)
        allowed = state.jobs.allowed_roots(roots_from_uris(roots.roots))
        return ServerInfo(
            server_version=resolve_version(),
            provenance=state.provenance(),
            batch_cap=state.config.batch_cap,
            loop_limit=state.config.loop_limit,
            loop_window_s=state.config.loop_window_s,
            allowed_roots=[str(r) for r in allowed],
        )

    # ------------------------------------------------------------------
    # Interactive mapping (gated and counted)
    # ------------------------------------------------------------------

    @server.tool(description=tools.MAP_ENTITY_DESCRIPTION)
    async def map_entity(
        name: str,
        entity_type: str,
        ctx: Context[AppState, Any],
        identifiers: dict[str, str] | None = None,
        annotation_mode: AnnotationMode = "missing",
    ) -> tools.MapEntityResult:
        state = _state(ctx)
        result = await _gated(
            state,
            lambda: state.interactive.map_entity(
                name,
                entity_type=entity_type,
                identifiers=dict(identifiers or {}),
                annotation_mode=annotation_mode,
            ),
            count=True,
        )
        shaped = _shape_and_flag(
            state, result, source="entity", entity_type=entity_type,
            identifiers=dict(identifiers or {}), annotation_mode=annotation_mode,
        )
        return tools.MapEntityResult(result=shaped, provenance=state.provenance())

    @server.tool(description=tools.MAP_BATCH_DESCRIPTION)
    async def map_batch(
        entities: list[BatchEntity],
        entity_type: str,
        ctx: Context[AppState, Any],
        annotation_mode: AnnotationMode = "missing",
    ) -> tools.MapBatchResult:
        state = _state(ctx)
        cap = state.config.batch_cap
        if len(entities) > cap:
            raise ToolError(
                f"map_batch takes at most {cap} entities (got {len(entities)}); prod answers "
                f"about 4-5 s per entity and a tool call must finish within ~60 s. Write the "
                f"entities to a TSV/CSV file and use map_file, which runs a resumable background "
                f"job."
            )
        if not entities:
            raise ToolError("map_batch needs at least one entity.")
        records: list[dict[str, Any]] = [
            {"name": e.name, "identifiers": dict(e.identifiers)} for e in entities
        ]
        results = await _gated(
            state,
            lambda: state.interactive.map_entities(
                records,
                entity_type=entity_type,
                annotation_mode=annotation_mode,
                sleep_on_rate_limit=False,
            ),
            count=True,
        )
        failure = tools.systemic_error(results, len(records))
        if failure is not None:
            raise ToolError(
                f"The whole batch failed: {tools.rate_limit_hint(failure)} No per-entity results "
                f"were returned."
            )
        return tools.MapBatchResult(
            results=[
                _shape_and_flag(
                    state, r, source="batch", entity_type=entity_type,
                    identifiers=dict(rec["identifiers"]), annotation_mode=annotation_mode,
                )
                for r, rec in zip(results, records, strict=True)
            ],
            provenance=state.provenance(),
        )

    # ------------------------------------------------------------------
    # Candidate review (1.7.0): weak rows only, own budget, partial results
    # ------------------------------------------------------------------

    @server.tool(description=cands.GET_CANDIDATES_DESCRIPTION)
    async def get_candidates(
        refs: list[str],
        ctx: Context[AppState, Any],
        roots: ClientRoots,
        n: int | None = None,
    ) -> cands.GetCandidatesResult:
        state = _state(ctx)
        cfg = state.config
        top_n = cfg.candidates_default_n if n is None else n
        if not 1 <= top_n <= cfg.candidates_max_n:
            raise ToolError(f"n must be between 1 and {cfg.candidates_max_n} (got {top_n}).")
        wanted = list(dict.fromkeys(refs))
        if not wanted:
            raise ToolError("get_candidates needs at least one ref.")
        if len(wanted) > cfg.candidates_refs_per_call:
            raise ToolError(
                f"get_candidates takes at most {cfg.candidates_refs_per_call} refs per call (got "
                f"{len(wanted)}); each is a full re-map on the shared deployment. Split them "
                f"across calls."
            )
        client_roots = roots_from_uris(roots.roots)
        records = [_load_ref(state, ref, client_roots) for ref in wanted]
        ref_jobs = list(dict.fromkeys(r.job_id for r in records if r.source == "job" and r.job_id))

        def triage_now() -> dict[str, Any]:
            found = {j: _triage_counts(state, j) for j in ref_jobs}
            return {j: c.model_dump() for j, c in found.items() if c is not None}

        strong = [r.ref_id for r in records if r.weak_trigger is None]
        if strong:
            raise ToolError(
                f"Reference(s) {', '.join(strong)} are not weak (the engine's answer was "
                "corroborated on the re-map that issued them), so there is nothing to review. "
                "Use the candidates already returned with them, or record_suggestion."
            )
        # 1.9.0: what a harmonize job captured is returned as is: no request, no budget.
        ready = {i: hit for i, r in enumerate(records)
                 if (hit := _captured(state, r, top_n)) is not None}
        records = [r for i, r in enumerate(records) if i not in ready]
        if not records:
            return cands.GetCandidatesResult(
                results=[ready[i] for i in sorted(ready)], provenance=state.provenance(),
                triage=triage_now(),
            )
        if state.candidate_budget.available() < len(records):
            raise ToolError(state.candidate_budget.refusal(len(records)))

        def remap(record: RefRecord) -> Callable[[], Awaitable[MappingResult]]:
            q = record.query
            if record.source == "entity":
                return lambda: state.interactive.map_entity(
                    q.name, entity_type=q.entity_type, identifiers=dict(q.identifiers),
                    annotation_mode=q.annotation_mode, kestrel_top_n=top_n,
                )

            async def one() -> MappingResult:
                results = await state.interactive.map_entities(
                    [{"name": q.name, "identifiers": dict(q.identifiers)}],
                    entity_type=q.entity_type, annotation_mode=q.annotation_mode,
                    kestrel_top_n=top_n, sleep_on_rate_limit=False,
                )
                if len(results) != 1:
                    raise BioMapperError("batch of one returned a different number of results")
                return results[0]

            return one

        def charge() -> None:
            try:
                state.candidate_budget.charge()
            except CandidateBudgetExhausted as exc:  # pre-checked; only a race lands here
                raise ToolError(str(exc)) from None

        # One budget for the whole call (Greptile #44): the pin wait, the re-maps and the build
        # re-read all come out of tool_deadline_s, so partial results return before a client's
        # ~60 s cancel instead of 5 + 50 + 5 s in the worst case.
        total = state.config.tool_deadline_s
        side = min(5.0, 0.1 * total)  # each of the pin wait and the build re-read
        end = anyio.current_time() + total
        await _await_pins(state, limit_s=side)
        outcomes = await _gated_partial(
            state, [remap(r) for r in records], on_attempt=charge,
            deadline_s=end - anyio.current_time() - side,
        )
        build = await _fresh_build(state, limit_s=max(0.0, end - anyio.current_time()))
        finished = [
            _finish_ref(state, record, result, reason, top_n, build)
            for record, (result, reason) in zip(records, outcomes, strict=True)
        ]
        for record, out in zip(records, finished, strict=True):
            _refresh_review_entry(state, record, out)
        fetched = iter(finished)
        return cands.GetCandidatesResult(
            results=[ready[i] if i in ready else next(fetched) for i in range(len(wanted))],
            provenance=state.provenance(),
            triage=triage_now(),
        )

    @server.tool(description=judg.RECORD_SUGGESTION_DESCRIPTION)
    async def record_suggestion(
        ref: str,
        choice: str,
        rationale: str,
        ctx: Context[AppState, Any],
        roots: ClientRoots,
    ) -> judg.SuggestionResult:
        state = _state(ctx)
        client_roots = roots_from_uris(roots.roots)
        store = judg.SuggestionStore(state.refs, wall_clock=state.config.wall_clock)

        def triage_dump(job_id: str) -> dict[str, int] | None:
            found = _triage_counts(state, job_id)
            return found.model_dump() if found is not None else None

        def harmonize_rows(job: HarmonizeJob) -> list[list[Any]]:
            index = rev.EntryStore(state.config.home).load(job.job_id)
            links = [e.ref for e in index.entries if e.kind == "link"] if index else []
            return [*store.job_rows(job.job_id), *store.link_rows(links)]

        try:
            ref_kind, _ = parse_ref(ref)
        except RefError as exc:
            raise ToolError(str(exc)) from None
        if ref_kind == "link":
            # A link review item of a harmonize job: same, different or cannot_tell.
            link_job, _index, entry = _load_link(state, ref, client_roots)
            try:
                answer = judg.validate_link_choice(choice)
                state.jobs.check_choices_writable(link_job)
            except (judg.JudgmentError, JobError) as exc:
                raise ToolError(str(exc)) from None
            made = store.record_link(
                ref, link_job.job_id, answer, rationale,
                nodes=[s.node for s in entry.sides],
                labels=[s.rows[0].name if s.rows else "" for s in entry.sides],
                reasons=entry.review_reasons or entry.bases,
            )
            try:
                written = str(state.jobs.write_choices(link_job, harmonize_rows(link_job)))
            except (JobError, OSError) as exc:
                raise ToolError(
                    f"The suggestion was recorded ({made.suggestion_id}), but "
                    f"{link_job.choices_path.name} could not be rewritten: {exc}"
                ) from None
            return judg.SuggestionResult(
                suggestion_id=made.suggestion_id, ref=ref, choice=made.choice,
                choice_source="link", supersedes=made.supersedes,
                recorded_utc=made.recorded_utc, choices_path=written,
                triage=triage_dump(link_job.job_id),
            )

        record = _load_ref(state, ref, client_roots)
        try:
            canonical, source, backing = judg.validate_choice(record, choice)
        except judg.JudgmentError as exc:
            raise ToolError(str(exc)) from None
        job = None
        if record.source == "job":
            job = state.jobs._load(record.job_id or "")
            if job is None:
                raise ToolError(f"Reference {ref!r} belongs to a job that no longer exists.")
            if isinstance(job, HarmonizeJob) and job.state not in FINISHED:
                raise ToolError(
                    f"Job {job.job_id} is {job.state}; suggestions on its review items are "
                    "recorded once it is complete."
                )
            try:
                state.jobs.check_choices_writable(job)
            except JobError as exc:
                raise ToolError(str(exc)) from None
        suggestion = store.record(record, canonical, source, rationale, backing)
        choices_path: str | None = None
        if job is not None:
            try:
                rows = (harmonize_rows(job) if isinstance(job, HarmonizeJob)
                        else store.job_rows(job.job_id))
                choices_path = str(state.jobs.write_choices(job, rows))
            except (JobError, OSError) as exc:
                raise ToolError(
                    f"The suggestion was recorded ({suggestion.suggestion_id}), but "
                    f"{job.choices_path.name} could not be rewritten: {exc}"
                ) from None
        return judg.SuggestionResult(
            suggestion_id=suggestion.suggestion_id,
            ref=record.ref_id,
            choice=suggestion.choice,
            choice_source=suggestion.choice_source,
            supersedes=suggestion.supersedes,
            recorded_utc=suggestion.recorded_utc,
            choices_path=choices_path,
            triage=triage_dump(job.job_id) if job is not None else None,
        )

    # Status-like keys (status, human_confirmed, ...) must be refused, not silently dropped: a
    # suggestion has no status, and an agent that thinks it set one would misreport it.
    _forbid_extra_arguments(server, "record_suggestion")

    # ------------------------------------------------------------------
    # Review items of a harmonize job (1.9.0): read-only, no request to BioMapper
    # ------------------------------------------------------------------

    @server.tool(description=tools.REVIEW_DESCRIPTIONS["list_review_items"])
    async def list_review_items(
        job_id: str,
        ctx: Context[AppState, Any],
        roots: ClientRoots,
        kind: Literal["row", "link"] | None = None,
        offset: int = 0,
        limit: int | None = None,
        status: tri.TriageStatus | None = None,
    ) -> rev.ReviewItemsPage:
        state = _state(ctx)
        cfg = state.config
        size = cfg.review_page_default if limit is None else limit
        size = min(size, cfg.review_page_max) if limit is None else size
        if not 1 <= size <= cfg.review_page_max:
            raise ToolError(
                f"limit must be between 1 and {cfg.review_page_max} (got {size}); a page takes "
                f"at most {cfg.review_page_max} items. Use next_offset for the next page."
            )
        if offset < 0:
            raise ToolError(f"offset must be 0 or more (got {offset}).")
        _job, index = _review_index(state, job_id, roots_from_uris(roots.roots))
        return rev.page(
            index, kind=kind, offset=offset, limit=size, suggestion_of=_suggestion_of(state),
            status=status,
            status_of=tri.lookup(cfg.home, job_id, tri.harmonize_items(index, state.refs)),
            triage=_triage_counts(state, job_id),
        )

    @server.tool(description=tools.REVIEW_DESCRIPTIONS["get_review_item"])
    async def get_review_item(
        ref: str, ctx: Context[AppState, Any], roots: ClientRoots
    ) -> rev.ReviewItemDetail:
        state = _state(ctx)
        client_roots = roots_from_uris(roots.roots)
        try:
            ref_kind, job_id = parse_ref(ref)
        except RefError as exc:
            raise ToolError(str(exc)) from None
        if ref_kind == "link":
            _job, index, entry = _load_link(state, ref, client_roots)
        else:
            record = _load_ref(state, ref, client_roots)
            if record.source != "job" or not isinstance(
                state.jobs._load(record.job_id or ""), HarmonizeJob
            ):
                raise ToolError(
                    f"Reference {ref!r} is not a review item of a harmonize job. Use "
                    "get_candidates for the weak rows of map_entity, map_batch and map_file."
                )
            _job, index = _review_index(state, record.job_id or "", client_roots)
            # A ref replaced by a later run mismatch still names its item: follow it forward.
            chain = {ref}
            for _ in range(5):
                if not record.superseded_by:
                    break
                chain.add(record.superseded_by)
                try:
                    record = state.refs.load(record.superseded_by)
                except RefError:
                    break
            found = next((e for e in index.entries
                          if e.kind == "row" and chain & {e.ref, e.superseding_ref}), None)
            if found is None:
                raise ToolError(f"No review item {ref!r} in job {record.job_id}.")
            entry = found
        out = rev.detail(entry, index, _suggestion_of(state)(entry))
        out.triage_status = tri.lookup(
            state.config.home, index.job_id, tri.harmonize_items(index, state.refs))(entry.ref)
        out.triage = _triage_counts(state, index.job_id)
        return out

    _forbid_extra_arguments(server, "list_review_items")
    _forbid_extra_arguments(server, "get_review_item")

    # ------------------------------------------------------------------
    # Triage (Phase 2): bulk statuses, proposed then confirmed. No request to BioMapper.
    # ------------------------------------------------------------------

    @server.tool(description=tri.SET_TRIAGE_DESCRIPTION)
    async def set_triage(
        job_id: str,
        items: list[tri.TriageInput],
        step: tri.TriageStep,
        ctx: Context[AppState, Any],
        roots: ClientRoots,
    ) -> tri.SetTriageResult:
        state = _state(ctx)
        cap = state.config.triage_max_items
        # The cap comes first: nothing is read or changed for a call over it.
        if len(items) > cap:
            raise ToolError(
                f"set_triage takes at most {cap} items per call (got {len(items)}). Nothing was "
                "changed. Split the items across calls."
            )
        if not items:
            raise ToolError("set_triage needs at least one item.")
        job, known = _triage_job(state, job_id, roots_from_uris(roots.roots))
        store = tri.TriageStore(state.config.home)

        def locked_update() -> tuple[int, int, list[tri.Rejected], tri.TriageRecord, Path]:
            # One lock across load -> apply -> save -> triage.tsv: concurrent sessions never lose
            # a change. Errors inside become ToolError; only taking the lock itself lands below.
            try:
                with store.locked(job_id):
                    try:
                        # Before any change: a triage.tsv the server does not own is never replaced.
                        state.jobs.check_triage_writable(job)
                        record = store.load(job_id)
                    except (JobError, tri.TriageError) as exc:
                        raise ToolError(str(exc)) from None
                    applied, unchanged, rejected = tri.apply(
                        record, known, items, step, state.config.wall_clock()
                    )
                    try:
                        if applied:
                            store.save(record)
                        path = state.jobs.write_triage(job, tri.tsv_rows(known, record))
                    except (JobError, tri.TriageError, OSError) as exc:
                        raise ToolError(
                            f"{job.triage_path.name} could not be rewritten ({exc}). The job's "
                            f"own triage record {'holds' if applied else 'is unchanged by'} this "
                            "call."
                        ) from None
                    return applied, unchanged, rejected, record, path
            except (tri.TriageError, OSError) as exc:
                raise ToolError(
                    f"The triage record of job {job_id} could not be locked ({exc})."
                ) from None

        # The lock can wait on another session: run it on a worker thread so this server's event
        # loop (other tools, background jobs, cancellation) never blocks on that wait.
        applied, unchanged, rejected, record, path = await anyio.to_thread.run_sync(locked_update)
        return tri.SetTriageResult(
            job_id=job_id, step=step, applied=applied, unchanged=unchanged, rejected=rejected,
            triage=tri.counts(known, record), triage_path=str(path),
            confirmed_top=tri.top_confirmed(known, record) if step == "confirmed" else [],
        )

    _forbid_extra_arguments(server, "set_triage")

    _register_job_tools(server)
    return server


def _forbid_extra_arguments(server: MCPServer[AppState], name: str) -> None:
    """Make one tool reject unknown arguments (``additionalProperties: false``).

    The SDK's argument model ignores extra keys by default and exposes no per-tool switch, so this
    swaps in a strict subclass. ``test_status_like_extra_keys_are_rejected_by_the_schema`` fails
    loudly if an SDK upgrade changes these internals.
    """
    tool = server._tool_manager.get_tool(name)
    assert tool is not None
    base = tool.fn_metadata.arg_model
    strict: type[BaseModel] = type(base.__name__, (base,), {
        "model_config": ConfigDict(**base.model_config, extra="forbid"),
        "__module__": base.__module__,
    })
    tool.fn_metadata.arg_model = strict  # type: ignore[assignment]
    tool.parameters = strict.model_json_schema(by_alias=True)


async def _fresh_build(state: AppState, limit_s: float = 5.0) -> str:
    """The KG build Kestrel reports now, read right after a re-map.

    The startup probe can be hours old in a long-lived session; verifying a re-map against it
    would miss a build change. A fresh read also refreshes the session's provenance. When
    Kestrel does not answer (in ``limit_s``), the last known build is used.
    """
    url = state.config.kestrel_url
    fresh: tuple[str, Any, str | None] | None = None
    with anyio.move_on_after(limit_s):
        fresh = await anyio.to_thread.run_sync(
            lambda: fetch_kg_build_info(url), abandon_on_cancel=True
        )
    if fresh is None or fresh[2] is not None:
        logger.warning("could not re-read the KG build; using the last known one")
        return state.provenance().kg_build
    version, kg, _ = fresh
    kestrel = {"url": url, "kestrel_version": version, "kg_build": kg.model_dump(),
               "error": None, "label": KESTREL_LABEL}
    if state.pins is not None:
        state.pins = {**state.pins, "kestrel": {**(state.pins.get("kestrel") or {}), **kestrel}}
    return kg_build_label({"kestrel": kestrel})


def _store_set(state: AppState, record: RefRecord, cset: CandidateSet) -> None:
    """Store a fetched set on the ref, merged into its latest copy on disk under its lock."""
    cands.store_set(state.refs, record, cset)


def _finish_ref(
    state: AppState,
    record: RefRecord,
    result: MappingResult | None,
    reason: str | None,
    n: int,
    build: str,
) -> cands.RefCandidates:
    """Turn one re-map outcome into the ref's status, and store what was fetched on the ref."""
    return cands.finish_ref(state.refs, utc(state.config.wall_clock()), record, result, reason,
                            n, build)


def _refresh_review_entry(state: AppState, record: RefRecord, out: cands.RefCandidates) -> None:
    """After a fetch on a harmonize job's reference, update its review item to match.

    Only for a finished job (the capture stage owns the index of a running one). A failure to
    write is logged, never raised: the fetch itself succeeded and is stored on the reference.
    """
    if record.source != "job":
        return
    job = state.jobs._load(record.job_id or "")
    if not isinstance(job, HarmonizeJob) or job.state not in FINISHED:
        return
    try:
        counts = rev.EntryStore(state.config.home).refresh(
            job.job_id, record.ref_id, out.status, out.reason, out.superseding_ref
        )
        # job_status reports the counts kept on the job record: keep them in step with the list.
        if counts is not None and counts != job.review:
            job.review = counts
            state.jobs._save(job)
    except OSError:
        logger.warning("could not update the review item of %s", record.ref_id, exc_info=True)


def _register_job_tools(server: MCPServer[AppState]) -> None:
    from biomapper.mcp.jobs import JOB_TOOL_DESCRIPTIONS, JobError

    @server.tool(description=tools.HARMONIZE_DESCRIPTIONS["harmonize_cohorts"])
    async def harmonize_cohorts(
        a: CohortSpec,
        b: CohortSpec,
        entity: str,
        ctx: Context[AppState, Any],
        roots: ClientRoots,
        output_dir: str | None = None,
        category: str | None = None,
    ) -> HarmonizeStatus:
        state = _state(ctx)
        try:
            return await state.jobs.harmonize.submit(
                kind="harmonize_cohorts", specs=[a, b], entity=entity, category=category,
                output_dir=output_dir, store_dir=None, remap_all=False,
                client_roots=roots_from_uris(roots.roots),
            )
        except JobError as exc:
            raise ToolError(str(exc)) from None

    @server.tool(description=tools.HARMONIZE_DESCRIPTIONS["harmonize_many"])
    async def harmonize_many(
        cohorts: list[CohortSpec],
        entity: str,
        ctx: Context[AppState, Any],
        roots: ClientRoots,
        output_dir: str | None = None,
        store_dir: str | None = None,
        category: str | None = None,
        remap_all: bool = False,
    ) -> HarmonizeStatus:
        state = _state(ctx)
        try:
            return await state.jobs.harmonize.submit(
                kind="harmonize_many", specs=list(cohorts), entity=entity, category=category,
                output_dir=output_dir, store_dir=store_dir, remap_all=remap_all,
                client_roots=roots_from_uris(roots.roots),
            )
        except JobError as exc:
            raise ToolError(str(exc)) from None

    # A misspelled option (remap=true, output=...) must be refused, not silently dropped: the
    # job would run for hours with a setting the agent believes it changed.
    _forbid_extra_arguments(server, "harmonize_cohorts")
    _forbid_extra_arguments(server, "harmonize_many")

    @server.tool(description=JOB_TOOL_DESCRIPTIONS["map_file"])
    async def map_file(
        path: str,
        name_column: str,
        entity_type: str,
        ctx: Context[AppState, Any],
        roots: ClientRoots,
        identifier_columns: dict[str, str] | None = None,
        output_path: str | None = None,
        annotation_mode: AnnotationMode = "missing",
        key_column: str | None = None,
        rerun: bool = False,
    ) -> JobStatus:
        state = _state(ctx)
        try:
            return await state.jobs.submit(
                path=path,
                name_column=name_column,
                entity_type=entity_type,
                identifier_columns=dict(identifier_columns or {}),
                output_path=output_path,
                annotation_mode=annotation_mode,
                key_column=key_column,
                rerun=rerun,
                client_roots=roots_from_uris(roots.roots),
            )
        except JobError as exc:
            raise ToolError(str(exc)) from None

    @server.tool(description=JOB_TOOL_DESCRIPTIONS["job_status"])
    async def job_status(
        ctx: Context[AppState, Any], roots: ClientRoots, job_id: str | None = None
    ) -> JobStatusList:
        state = _state(ctx)
        try:
            return await state.jobs.status(job_id, client_roots=roots_from_uris(roots.roots))
        except JobError as exc:
            raise ToolError(str(exc)) from None

    @server.tool(description=JOB_TOOL_DESCRIPTIONS["resume_job"])
    async def resume_job(
        job_id: str, ctx: Context[AppState, Any], roots: ClientRoots
    ) -> JobStatusBase:
        state = _state(ctx)
        try:
            return await state.jobs.resume(job_id, client_roots=roots_from_uris(roots.roots))
        except JobError as exc:
            raise ToolError(str(exc)) from None

    @server.tool(description=JOB_TOOL_DESCRIPTIONS["cancel_job"])
    async def cancel_job(
        job_id: str, ctx: Context[AppState, Any], roots: ClientRoots
    ) -> JobStatusBase:
        state = _state(ctx)
        try:
            return await state.jobs.cancel(job_id, client_roots=roots_from_uris(roots.roots))
        except JobError as exc:
            raise ToolError(str(exc)) from None


def run() -> None:
    """Run the stdio server. Logs go to stderr; stdout carries only the MCP transport."""
    logging.basicConfig(
        stream=sys.stderr, level=logging.INFO, format="%(asctime)s %(name)s %(message)s"
    )
    build_server().run("stdio")

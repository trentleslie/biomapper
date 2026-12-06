"""Triage of review items: set_triage, its history, triage.tsv, and the counts in tool results."""

from __future__ import annotations

import asyncio
import csv
import json
from collections import Counter
from pathlib import Path

import httpx
import pytest
import respx
from mcp import Client

from biomapper.mcp.server import build_server
from biomapper.mcp.triage import MAX_REASON, TRIAGE_COLUMNS, TRIAGE_MARKER, safe_cell
from tests.mcp_server.harmonize_helpers import (
    Scripted,
    cfg,
    error_text,
    node,
    payload,
    spec,
    wait_h,
    write_cohort,
)
from tests.mcp_server.mcp_helpers import API, batch_response, entity_result, healthy_routes

N = 40
NAMES = [f"weak{i:02d}" for i in range(N)]
TABLE = {name: node(f"T:{i}", cert="uncorroborated") for i, name in enumerate(NAMES)}
ST = "biolink:SmallMolecule"


@pytest.fixture()
def router():
    with respx.mock(assert_all_called=False) as r:
        healthy_routes(r)
        yield r


@pytest.fixture()
def data(tmp_path) -> Path:
    d = tmp_path / "data"
    d.mkdir()
    return d


async def harmonized(client: Client, data: Path) -> tuple[str, list[str]]:
    """Run a two-cohort job with N weak entities: ``(job_id, refs by impact)``."""
    cohorts = [spec(write_cohort(data / "c1.tsv", NAMES)),
               spec(write_cohort(data / "c2.tsv", NAMES))]
    job = payload(await client.call_tool(
        "harmonize_many", {"cohorts": cohorts, "entity": "metabolites"}))
    done = await wait_h(client, job["job_id"], "complete")
    refs: list[str] = []
    offset: int | None = 0
    while offset is not None:
        page = payload(await client.call_tool(
            "list_review_items", {"job_id": done["job_id"], "offset": offset, "limit": 50}))
        refs += [i["ref"] for i in page["items"]]
        offset = page["next_offset"]
    assert len(refs) == N
    return done["job_id"], refs


async def triage(client: Client, job_id: str, items: list[dict], step: str) -> dict:
    return payload(await client.call_tool(
        "set_triage", {"job_id": job_id, "items": items, "step": step}))


def sort_of(refs: list[str], status: str = "send_to_experts", reason: str = "unsure") -> list[dict]:
    return [{"ref": r, "status": status, "reason": reason} for r in refs]


def tsv(path: Path) -> list[dict[str, str]]:
    lines = path.read_text().splitlines()
    assert lines[0] == TRIAGE_MARKER
    rows = list(csv.DictReader(lines[1:], delimiter="\t"))
    assert list(rows[0]) == TRIAGE_COLUMNS
    return rows


def tsv_counts(path: Path) -> dict[str, int]:
    rows = tsv(path)
    by_status = Counter(r["status"] for r in rows)
    by_step = Counter(r["step"] for r in rows)
    return {"total": len(rows), "send_to_experts": by_status["send_to_experts"],
            "settled": by_status["settled"], "left_as_is": by_status["left_as_is"],
            "proposed": by_step["proposed"], "confirmed": by_step["confirmed"],
            "untouched": by_step[""]}


def history(config, job_id: str) -> dict[str, list[dict]]:
    path = config.home / "jobs" / job_id / "triage" / "triage.json"
    return json.loads(path.read_text())["items"]


# ---------------------------------------------------------------------------
# Propose, then confirm
# ---------------------------------------------------------------------------


async def test_proposing_then_confirming_forty_items(router, tmp_path, data) -> None:
    Scripted(TABLE).mount(router)
    config = cfg(tmp_path, data)
    async with Client(build_server(config)) as client:
        job_id, refs = await harmonized(client, data)
        proposed = await triage(client, job_id, sort_of(refs), "proposed")
        assert proposed["applied"] == N and proposed["rejected"] == []
        assert proposed["triage"]["proposed"] == N and proposed["triage"]["confirmed"] == 0
        assert proposed["confirmed_top"] == []

        confirmed = await triage(client, job_id, sort_of(refs), "confirmed")
        assert confirmed["applied"] == N and confirmed["rejected"] == []
        counts = confirmed["triage"]
        assert counts["confirmed"] == N and counts["proposed"] == 0
        assert counts["send_to_experts"] == N and counts["total"] == N
        assert len(confirmed["confirmed_top"]) == 10
        assert {t["status"] for t in confirmed["confirmed_top"]} == {"send_to_experts"}

        path = Path(confirmed["triage_path"])
        assert path.name == "triage.tsv" and (path.parent / "choices.tsv").parent.is_dir()
        assert tsv_counts(path) == counts
        assert {r["relayed_by"] for r in tsv(path)} == {"agent"}

        # Every later tool result reports the same counts as the file.
        page = payload(await client.call_tool("list_review_items", {"job_id": job_id}))
        assert page["triage"] == counts
        assert {i["triage_status"] for i in page["items"]} == {"send_to_experts"}
        item = payload(await client.call_tool("get_review_item", {"ref": refs[0]}))
        assert item["triage"] == counts and item["triage_status"] == "send_to_experts"
        got = payload(await client.call_tool("get_candidates", {"refs": [refs[0]]}))
        assert got["triage"] == {job_id: counts}
        said = payload(await client.call_tool(
            "record_suggestion", {"ref": refs[0], "choice": "none", "rationale": "no fit"}))
        assert said["triage"] == counts
        status = payload(await client.call_tool("job_status", {"job_id": job_id}))
        assert status["harmonize_jobs"][0]["triage"] == counts
    for events in history(config, job_id).values():
        assert [e["step"] for e in events] == ["proposed", "confirmed"]
        assert {e["relayed_by"] for e in events} == {"agent"}


async def test_a_changed_status_at_confirm_keeps_the_proposal_in_history(
    router, tmp_path, data
) -> None:
    Scripted(TABLE).mount(router)
    config = cfg(tmp_path, data)
    async with Client(build_server(config)) as client:
        job_id, refs = await harmonized(client, data)
        await triage(client, job_id, sort_of(refs), "proposed")
        changed = refs[:3]
        items = sort_of(changed, "settled", "researcher knows these") + sort_of(refs[3:])
        confirmed = await triage(client, job_id, items, "confirmed")
        assert confirmed["triage"]["settled"] == 3
        assert confirmed["triage"]["send_to_experts"] == N - 3
        assert confirmed["triage"]["confirmed"] == N
        assert tsv_counts(Path(confirmed["triage_path"])) == confirmed["triage"]

        settled = payload(await client.call_tool(
            "list_review_items", {"job_id": job_id, "status": "settled"}))
        assert settled["total"] == 3 and {i["ref"] for i in settled["items"]} == set(changed)
        left = payload(await client.call_tool(
            "list_review_items", {"job_id": job_id, "status": "left_as_is"}))
        assert left["total"] == 0 and left["items"] == []
    events = history(config, job_id)
    for ref in changed:
        assert [(e["step"], e["status"]) for e in events[ref]] == [
            ("proposed", "send_to_experts"), ("confirmed", "settled")]
        assert events[ref][1]["reason"] == "researcher knows these"


async def test_unmentioned_items_are_left_as_is_and_a_repeat_changes_nothing(
    router, tmp_path, data
) -> None:
    Scripted(TABLE).mount(router)
    config = cfg(tmp_path, data)
    async with Client(build_server(config)) as client:
        job_id, refs = await harmonized(client, data)
        first = await triage(client, job_id, sort_of(refs[:5]), "proposed")
        assert first["triage"] == {"total": N, "send_to_experts": 5, "settled": 0,
                                   "left_as_is": N - 5, "proposed": 5, "confirmed": 0,
                                   "untouched": N - 5}
        path = Path(first["triage_path"])
        rows = tsv(path)
        assert len(rows) == N  # one row per review item, including those left as is
        assert sum(1 for r in rows if r["status"] == "left_as_is" and r["step"] == "") == N - 5
        before = (history(config, job_id), path.read_text())

        again = await triage(client, job_id, sort_of(refs[:5]), "proposed")
        assert again["applied"] == 0 and again["unchanged"] == 5
        assert again["triage"] == first["triage"]
    assert (history(config, job_id), path.read_text()) == before


# ---------------------------------------------------------------------------
# Refusals
# ---------------------------------------------------------------------------


async def test_bad_items_are_rejected_one_by_one_and_valid_ones_apply(
    router, tmp_path, data
) -> None:
    Scripted(TABLE).mount(router)
    config = cfg(tmp_path, data)
    interactive = "ref-" + "a" * 32
    other_job = "lref-0123456789abcdef-" + "a" * 24
    async with Client(build_server(config)) as client:
        job_id, refs = await harmonized(client, data)
        unknown = f"lref-{job_id}-" + "b" * 24
        items = [
            {"ref": refs[0], "status": "settled", "reason": "fine"},
            {"ref": refs[1], "status": "maybe", "reason": "x"},
            {"ref": unknown, "status": "settled", "reason": "x"},
            {"ref": interactive, "status": "settled", "reason": "x"},
            {"ref": other_job, "status": "settled", "reason": "x"},
            {"ref": "not a ref", "status": "settled", "reason": "x"},
            {"ref": refs[2], "status": "Send to experts"},
        ]
        out = await triage(client, job_id, items, "proposed")
        assert out["applied"] == 2
        why = {r["ref"]: r["reason"] for r in out["rejected"]}
        assert set(why) == {refs[1], unknown, interactive, other_job, "not a ref"}
        assert "not a status" in why[refs[1]]
        assert "No review item" in why[unknown]
        assert "interactive" in why[interactive].lower()
        assert "0123456789abcdef" in why[other_job]
        assert out["triage"]["settled"] == 1 and out["triage"]["send_to_experts"] == 1

        # Confirming an item that was never proposed is rejected for that item only.
        confirm = await triage(client, job_id, sort_of([refs[0], refs[5]], "settled", "fine"),
                               "confirmed")
        assert confirm["applied"] == 1
        assert [r["ref"] for r in confirm["rejected"]] == [refs[5]]
        assert "Never proposed" in confirm["rejected"][0]["reason"]
        assert confirm["triage"]["confirmed"] == 1
    events = history(config, job_id)
    assert set(events) == {refs[0], refs[2]}


async def test_a_call_over_the_item_cap_is_refused_before_any_change(
    router, tmp_path, data
) -> None:
    Scripted(TABLE).mount(router)
    config = cfg(tmp_path, data, triage_max_items=3)
    async with Client(build_server(config)) as client:
        job_id, refs = await harmonized(client, data)
        text = error_text(await client.call_tool(
            "set_triage", {"job_id": job_id, "items": sort_of(refs[:4]), "step": "proposed"}))
        assert "at most 3" in text and "Nothing was changed" in text
        status = payload(await client.call_tool("job_status", {"job_id": job_id}))
        out_dir = Path(status["harmonize_jobs"][0]["output_dir"])
        assert not (out_dir / "triage.tsv").exists()
        assert not (config.home / "jobs" / job_id / "triage").exists()
        assert "triage" not in status["harmonize_jobs"][0]
        # An unknown argument is refused by the schema, not dropped.
        assert (await client.call_tool("set_triage", {
            "job_id": job_id, "items": sort_of(refs[:1]), "step": "proposed",
            "human_confirmed": True})).is_error


async def test_a_foreign_or_linked_triage_file_is_not_replaced(router, tmp_path, data) -> None:
    Scripted(TABLE).mount(router)
    config = cfg(tmp_path, data)
    async with Client(build_server(config)) as client:
        job_id, refs = await harmonized(client, data)
        status = payload(await client.call_tool("job_status", {"job_id": job_id}))
        path = Path(status["harmonize_jobs"][0]["output_dir"]) / "triage.tsv"
        call = {"job_id": job_id, "items": sort_of(refs[:2]), "step": "proposed"}

        path.write_text("my own notes\n")
        text = error_text(await client.call_tool("set_triage", call))
        assert "not the server-owned triage file" in text
        assert path.read_text() == "my own notes\n"

        path.unlink()
        target = data / "elsewhere.tsv"
        target.write_text(TRIAGE_MARKER + "\n")
        path.symlink_to(target)
        text = error_text(await client.call_tool("set_triage", call))
        assert "link" in text
        assert path.is_symlink() and target.read_text() == TRIAGE_MARKER + "\n"
        # Nothing was recorded by either refused call.
        assert not (config.home / "jobs" / job_id / "triage").exists()

        path.unlink()
        assert (await triage(client, job_id, call["items"], "proposed"))["applied"] == 2


async def test_cells_are_spreadsheet_safe_and_a_long_reason_is_capped(
    router, tmp_path, data
) -> None:
    Scripted(TABLE).mount(router)
    config = cfg(tmp_path, data)
    async with Client(build_server(config)) as client:
        job_id, refs = await harmonized(client, data)
        out = await triage(client, job_id, [
            {"ref": refs[0], "status": "settled", "reason": "=HYPERLINK(\"http://x\")"},
            {"ref": refs[1], "status": "settled", "reason": "y" * (MAX_REASON + 200)},
        ], "proposed")
        rows = {r["ref"]: r for r in tsv(Path(out["triage_path"]))}
    assert rows[refs[0]]["reason"] == "'=HYPERLINK(\"http://x\")"
    assert rows[refs[1]]["reason"] == "y" * MAX_REASON
    assert history(config, job_id)[refs[0]][0]["reason"].startswith("=HYPERLINK")
    for start in ("=", "+", "-", "@", "\t", "\r"):
        assert safe_cell(start + "x") == "'" + start + "x"
    assert safe_cell("plain") == "plain" and safe_cell(None) == ""


# ---------------------------------------------------------------------------
# File-mapping jobs
# ---------------------------------------------------------------------------


async def test_triage_on_a_map_file_job_writes_beside_its_output(router, tmp_path, data) -> None:
    src = data / "p.tsv"
    src.write_text("name\nglucose\nfructose\nfine\n")
    config = cfg(tmp_path, data)

    async def batch(request: httpx.Request) -> httpx.Response:
        ents = json.loads(request.content)["entities"]
        rows = [entity_result(e["name"],
                              cert="corroborated" if e["name"] == "fine" else "uncorroborated")
                for e in ents]
        return httpx.Response(200, json=batch_response(rows))

    router.post(f"{API}/map/batch").mock(side_effect=batch)
    async with Client(build_server(config)) as client:
        job = payload(await client.call_tool(
            "map_file", {"path": str(src), "name_column": "name", "entity_type": ST}))
        job_id = job["job_id"]
        for _ in range(500):
            st = payload(await client.call_tool("job_status", {"job_id": job_id}))["jobs"][0]
            if st["state"] == "complete":
                break
            await asyncio.sleep(0.02)
        assert st["state"] == "complete" and "triage" not in st
        output = Path(st["output_path"])
        main_before = output.read_bytes()
        weak = (data / "p.biomapper.weak.tsv").read_text().splitlines()[1:]
        refs = [line.split("\t")[-1] for line in weak]
        assert len(refs) == 2

        out = await triage(client, job_id, sort_of(refs[:1]) + [
            {"ref": "ref-" + "c" * 32, "status": "settled"}], "proposed")
        assert out["applied"] == 1 and len(out["rejected"]) == 1
        assert out["triage"] == {"total": 2, "send_to_experts": 1, "settled": 0,
                                 "left_as_is": 1, "proposed": 1, "confirmed": 0, "untouched": 1}
        path = Path(out["triage_path"])
        assert path == data / "p.biomapper.triage.tsv"
        assert tsv_counts(path) == out["triage"]
        assert {r["label"] for r in tsv(path)} == {"glucose", "fructose"}
        assert output.read_bytes() == main_before

        done = await triage(client, job_id, sort_of(refs[:1], "settled", "ok"), "confirmed")
        assert done["triage"]["confirmed"] == 1 and done["triage"]["settled"] == 1
        st = payload(await client.call_tool("job_status", {"job_id": job_id}))["jobs"][0]
        assert st["triage"] == done["triage"]
        assert output.read_bytes() == main_before


# ---------------------------------------------------------------------------
# Review fixes (PR #57): the whole reference chain, and one lock across a call
# ---------------------------------------------------------------------------


def test_harmonize_items_accept_every_reference_in_a_mismatch_chain() -> None:
    """A -> B -> C: get_review_item follows the chain, so B names the item too, not only A, C."""
    from types import SimpleNamespace

    from biomapper.mcp import triage as tri

    links = {"jref-a": "jref-b", "jref-b": "jref-c", "jref-c": None}
    refs = SimpleNamespace(load=lambda r: SimpleNamespace(superseded_by=links[r]))
    entry = SimpleNamespace(ref="jref-a", kind="row", impact=3, label="x", superseding_ref="jref-c")
    (item,) = tri.harmonize_items(SimpleNamespace(entries=[entry]), refs)
    assert item.ref == "jref-a" and item.aliases == {"jref-a", "jref-b", "jref-c"}

    # a cycle or an unreadable link ends the walk without looping or failing
    looped = {"jref-a": "jref-b", "jref-b": "jref-a"}
    refs2 = SimpleNamespace(load=lambda r: SimpleNamespace(superseded_by=looped[r]))
    (item2,) = tri.harmonize_items(SimpleNamespace(entries=[entry]), refs2)
    assert item2.aliases == {"jref-a", "jref-b", "jref-c"}


def test_the_triage_lock_is_exclusive_across_processes(tmp_path) -> None:
    import subprocess
    import sys

    from biomapper.mcp import triage as tri

    store = tri.TriageStore(tmp_path)
    store.path("job-x").parent.parent.mkdir(parents=True)   # a finished job's directory exists
    lock_file = store.path("job-x").parent.parent / ".triage.lock"
    probe = ("import fcntl,os,sys; fd=os.open(sys.argv[1], os.O_RDWR)\n"
             "try:\n    fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB); sys.exit(0)\n"
             "except BlockingIOError:\n    sys.exit(7)\n")
    with store.locked("job-x"):
        held = subprocess.run([sys.executable, "-c", probe, str(lock_file)]).returncode
    free = subprocess.run([sys.executable, "-c", probe, str(lock_file)]).returncode
    assert held == 7, "another process could take the lock while a set_triage held it"
    assert free == 0


async def test_set_triage_saves_while_holding_the_job_lock(
    router, tmp_path, data, monkeypatch
) -> None:
    from biomapper.mcp import triage as tri

    Scripted(TABLE).mount(router)
    config = cfg(tmp_path, data)
    held: list[bool] = []
    depth = {"n": 0}
    real_locked, real_save = tri.TriageStore.locked, tri.TriageStore.save

    def locked(self, job_id):
        import contextlib

        @contextlib.contextmanager
        def cm():
            with real_locked(self, job_id):
                depth["n"] += 1
                try:
                    yield
                finally:
                    depth["n"] -= 1
        return cm()

    def save(self, record):
        held.append(depth["n"] > 0)
        return real_save(self, record)

    monkeypatch.setattr(tri.TriageStore, "locked", locked)
    monkeypatch.setattr(tri.TriageStore, "save", save)
    async with Client(build_server(config)) as client:
        job_id, refs = await harmonized(client, data)
        out = await triage(client, job_id, sort_of(refs[:3]), "proposed")
    assert out["applied"] == 3
    assert held == [True], "the record was saved outside the per-job lock"


async def test_a_held_triage_lock_does_not_block_the_event_loop(router, tmp_path, data) -> None:
    """While another session holds the job lock, set_triage waits on a worker thread: the server's
    event loop keeps running (a ticker keeps advancing), and the call completes once released."""
    import subprocess
    import sys

    import anyio

    Scripted(TABLE).mount(router)
    config = cfg(tmp_path, data)
    async with Client(build_server(config)) as client:
        job_id, refs = await harmonized(client, data)
        lock_file = config.home / "jobs" / job_id / ".triage.lock"
        holder = subprocess.Popen(
            [sys.executable, "-c",
             "import fcntl,os,sys,time; fd=os.open(sys.argv[1], os.O_RDWR|os.O_CREAT, 0o600);"
             "fcntl.flock(fd, fcntl.LOCK_EX); print('held', flush=True); time.sleep(1.5)",
             str(lock_file)],
            stdout=subprocess.PIPE, text=True)
        assert holder.stdout is not None and holder.stdout.readline().strip() == "held"
        ticks = 0
        result: dict = {}

        async def ticker() -> None:
            nonlocal ticks
            while not result:
                ticks += 1
                await anyio.sleep(0.05)

        async def call() -> None:
            result.update(await triage(client, job_id, sort_of(refs[:2]), "proposed"))

        async with anyio.create_task_group() as tg:
            tg.start_soon(ticker)
            tg.start_soon(call)
        holder.wait(timeout=10)
    assert result["applied"] == 2
    assert ticks >= 10, f"the event loop stalled while the lock was held ({ticks} ticks)"

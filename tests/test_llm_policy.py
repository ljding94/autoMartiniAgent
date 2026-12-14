"""LLMPolicy endpoint handling + the shared LLM CLI/config resolution.

No network: ``requests.post`` is replaced by a fake that records each request
body and replays canned chat-completion responses.
"""

from __future__ import annotations

import argparse
import json

import pytest

from agent import loop
from agent.loop import LLMPolicy, add_llm_args, llm_settings


class _Resp:
    def __init__(self, data, status=200):
        self._data, self.status_code = data, status

    def raise_for_status(self):
        if self.status_code >= 400:
            raise RuntimeError(f"HTTP {self.status_code}")

    def json(self):
        return self._data


def _choice(*, tool=None, args=None, content=None, finish=None):
    msg = {"role": "assistant", "content": content}
    if tool:
        msg["tool_calls"] = [{"id": f"call_{tool}", "type": "function",
                              "function": {"name": tool, "arguments": args}}]
    return {"choices": [{"message": msg,
                         "finish_reason": finish or ("tool_calls" if tool else "stop")}]}


EDIT = json.dumps({"thought": "move C9", "ops": [
    {"op": "reassign", "atom_names": ["C9"], "from_role": 5, "to_role": 4}]})


@pytest.fixture
def fake_post(monkeypatch):
    """Returns (calls, queue): push responses onto ``queue``; inspect ``calls``."""
    calls: list[dict] = []
    queue: list[dict] = []

    def post(url, headers=None, json=None, timeout=None):
        calls.append({"url": url, "headers": headers, "body": json, "timeout": timeout,
                      "messages": [dict(m) for m in json["messages"]]})
        return _Resp(queue.pop(0))

    import requests
    monkeypatch.setattr(requests, "post", post)
    for var in ("OPENROUTER_API_KEY", "OPENAI_API_KEY", "OPENAI_BASE_URL",
                loop.LLM_CONFIG_ENV):
        monkeypatch.delenv(var, raising=False)
    return calls, queue


def test_keyless_self_hosted_endpoint_sends_no_auth(fake_post):
    calls, queue = fake_post
    queue.append(_choice(tool="edit_mapping", args=EDIT))
    pol = LLMPolicy("ergo", base_url="http://llm.local:8000/v1/")
    a = pol.propose("obs")
    assert a.ops[0]["atom_names"] == ["C9"] and not a.submit
    assert calls[0]["url"] == "http://llm.local:8000/v1/chat/completions"
    assert "Authorization" not in calls[0]["headers"]


def test_openrouter_still_requires_a_key(fake_post):
    with pytest.raises(RuntimeError, match="OpenRouter"):
        LLMPolicy("anthropic/claude-sonnet-4.6")


def test_key_from_env_is_sent(fake_post, monkeypatch):
    calls, queue = fake_post
    monkeypatch.setenv("MY_KEY", "sk-test")
    queue.append(_choice(tool="submit", args="{}"))
    LLMPolicy("m", base_url="http://x/v1", api_key_env="MY_KEY").propose("obs")
    assert calls[0]["headers"]["Authorization"] == "Bearer sk-test"


def test_extra_body_and_tool_choice_reach_the_request(fake_post):
    calls, queue = fake_post
    queue.append(_choice(tool="edit_mapping", args=EDIT))
    LLMPolicy("ergo", base_url="http://x/v1", tool_choice="required", timeout=900,
              extra_body={"chat_template_kwargs": {"enable_thinking": False},
                          "model": "must-not-override"}).propose("obs")
    body = calls[0]["body"]
    assert body["tool_choice"] == "required"
    assert body["chat_template_kwargs"] == {"enable_thinking": False}
    assert body["model"] == "ergo"            # core keys win over extra_body
    assert calls[0]["timeout"] == 900


def test_bad_tool_choice_rejected(fake_post):
    with pytest.raises(ValueError):
        LLMPolicy("m", base_url="http://x/v1", tool_choice="any")


def test_no_tool_call_is_retried_with_a_reminder(fake_post):
    calls, queue = fake_post
    queue.append(_choice(content="", finish="length"))       # reasoning ran out
    queue.append(_choice(tool="edit_mapping", args=EDIT))
    a = LLMPolicy("ergo", base_url="http://x/v1").propose("obs")
    assert not a.submit and a.ops
    assert len(calls) == 2
    reminder = calls[1]["messages"][-1]
    assert reminder["role"] == "user" and "cut off at the token limit" in reminder["content"]


def test_gives_up_as_submit_after_retries(fake_post):
    calls, queue = fake_post
    queue.extend([_choice(content="thinking...", finish="length")] * 3)
    a = LLMPolicy("ergo", base_url="http://x/v1", max_retries=2).propose("obs")
    assert a.submit and "finish_reason=length" in a.thought
    assert len(calls) == 3


def test_dict_arguments_accepted_and_history_stays_valid(fake_post):
    calls, queue = fake_post
    queue.append(_choice(tool="edit_mapping", args=json.loads(EDIT)))  # dict, not str
    queue.append(_choice(tool="submit", args='{"thought": "done"}'))
    pol = LLMPolicy("ergo", base_url="http://x/v1")
    a = pol.propose("obs1")
    assert a.ops[0]["to_role"] == 4
    b = pol.propose("obs2")
    assert b.submit and b.thought == "done"
    # second request answers the first tool call with a tool message, args re-serialised
    msgs = calls[1]["messages"]
    assert isinstance(msgs[-2]["tool_calls"][0]["function"]["arguments"], str)
    assert msgs[-1] == {"role": "tool", "tool_call_id": "call_edit_mapping", "content": "obs2"}


def test_empty_ops_is_retried_and_kept_out_of_history(fake_post):
    calls, queue = fake_post
    queue.append(_choice(tool="edit_mapping", args='{"thought": "", "ops": []}'))
    queue.append(_choice(tool="edit_mapping", args=EDIT))
    queue.append(_choice(tool="submit", args="{}"))
    pol = LLMPolicy("ergo", base_url="http://x/v1")
    a = pol.propose("obs1")
    assert a.ops and not a.submit and len(calls) == 2
    assert "with no ops" in calls[1]["messages"][-1]["content"]
    pol.propose("obs2")
    # the failed empty call and the reminder never entered the conversation
    hist = calls[2]["messages"]
    assert [m["role"] for m in hist] == ["system", "user", "assistant", "tool"]
    assert '"ops": []' not in json.dumps(hist)


def test_unparseable_arguments_are_retried(fake_post):
    calls, queue = fake_post
    queue.append(_choice(tool="edit_mapping", args="{not json"))
    queue.append(_choice(tool="edit_mapping", args=EDIT))
    a = LLMPolicy("ergo", base_url="http://x/v1").propose("obs")
    assert a.ops and "not valid JSON" in calls[1]["messages"][-1]["content"]


def test_persistent_empty_edits_give_up_as_submit(fake_post):
    calls, queue = fake_post
    queue.extend([_choice(tool="edit_mapping", args="{}")] * 3)
    pol = LLMPolicy("ergo", base_url="http://x/v1", max_retries=2)
    a = pol.propose("obs")
    assert a.submit and "with no ops" in a.thought and len(calls) == 3
    assert pol._pending_tool_call_id is None   # nothing owed; next obs goes as a user turn


def test_describe_has_no_secret(fake_post, monkeypatch):
    monkeypatch.setenv("MY_KEY", "sk-secret")
    d = LLMPolicy("ergo", base_url="http://x/v1", api_key_env="MY_KEY").describe()
    assert d["model"] == "ergo" and "sk-secret" not in json.dumps(d)


# ---------- CLI / config resolution ----------


def _parse(argv, **cmd_defaults):
    p = argparse.ArgumentParser()
    add_llm_args(p, **cmd_defaults)
    return p.parse_args(argv)


def test_settings_precedence(tmp_path, monkeypatch):
    monkeypatch.delenv(loop.LLM_CONFIG_ENV, raising=False)
    # command default only
    s = llm_settings(_parse([], model="cmd-model", temperature=0.6))
    assert s["model"] == "cmd-model" and s["temperature"] == 0.6
    assert s["tool_choice"] == "auto" and s["timeout"] == 600
    # config beats command default; CLI beats config
    cfg = tmp_path / "llm.json"
    cfg.write_text(json.dumps({"model": "ergo", "base_url": "http://x/v1",
                               "tool_choice": "required", "temperature": 0.2,
                               "extra_body": {"top_p": 0.9}}))
    s = llm_settings(_parse(["--llm-config", str(cfg), "--temperature", "0.0"],
                            model="cmd-model", temperature=0.6))
    assert s["model"] == "ergo" and s["tool_choice"] == "required"
    assert s["temperature"] == 0.0 and s["extra_body"] == {"top_p": 0.9}


def test_config_from_env_and_no_thinking_merge(tmp_path, monkeypatch):
    cfg = tmp_path / "llm.json"
    cfg.write_text(json.dumps({"model": "ergo",
                               "extra_body": {"chat_template_kwargs": {"foo": 1}}}))
    monkeypatch.setenv(loop.LLM_CONFIG_ENV, str(cfg))
    s = llm_settings(_parse(["--no-thinking", "--extra-body", '{"top_k": 5}']))
    assert s["model"] == "ergo"
    assert s["extra_body"] == {"chat_template_kwargs": {"foo": 1, "enable_thinking": False},
                               "top_k": 5}


def test_config_rejects_unknown_keys(tmp_path):
    cfg = tmp_path / "llm.json"
    cfg.write_text(json.dumps({"model": "ergo", "api_key": "sk-oops"}))
    with pytest.raises(ValueError, match="unknown LLM config key"):
        loop.load_llm_config(cfg)


def test_example_config_is_valid():
    from pathlib import Path
    ex = Path(__file__).resolve().parents[1] / "examples" / "llm_config.example.json"
    cfg = loop.load_llm_config(ex)
    assert cfg["tool_choice"] in ("auto", "required")

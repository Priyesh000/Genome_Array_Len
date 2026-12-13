"""Trusted host broker. Fixed HTTPS destinations, no redirects, SDK tools or retries."""
import http.client
import json
import os
import re

KEYS = {"openai": "OPENAI_API_KEY", "anthropic": "ANTHROPIC_API_KEY", "gemini": "GEMINI_API_KEY"}


def request(provider, model, prompt):
    if not re.fullmatch(r"[A-Za-z0-9._-]{1,100}", model) or model.startswith("."):
        raise ValueError("Expected a bare provider model ID")
    messages = [{"role": "user", "content": prompt}]
    if provider == "openai":
        return ("api.openai.com", "/v1/responses",
                dict(model=model, input=messages, store=False, max_output_tokens=1200))
    if provider == "anthropic":
        return ("api.anthropic.com", "/v1/messages",
                dict(model=model, messages=messages, max_tokens=1000))
    if provider == "gemini":
        return ("generativelanguage.googleapis.com", f"/v1beta/models/{model}:generateContent",
                dict(contents=[dict(role="user", parts=[dict(text=prompt)])],
                     generationConfig=dict(maxOutputTokens=1200)))
    raise ValueError("Unknown provider")


def send(provider, target):
    host, path, body = target
    key = os.environ[KEYS[provider]]
    headers = {"Content-Type": "application/json"}
    if provider == "openai":
        headers["Authorization"] = "Bearer " + key
    elif provider == "anthropic":
        headers.update({"x-api-key": key, "anthropic-version": "2023-06-01"})
    else:
        headers["x-goog-api-key"] = key
    connection = http.client.HTTPSConnection(host, timeout=90)
    try:
        connection.request("POST", path, json.dumps(body), headers)
        response = connection.getresponse()
        raw = response.read(1_048_577)
        if response.status != 200 or len(raw) > 1_048_576:
            raise RuntimeError("Provider request failed")
        data = json.loads(raw)
    finally:
        connection.close()
    if provider == "openai":
        parts = [part for item in data["output"] if item["type"] == "message"
                 for part in item["content"] if part["type"] == "output_text"]
    elif provider == "anthropic":
        parts = [part for part in data["content"] if part["type"] == "text"]
    else:
        parts = data["candidates"][0]["content"]["parts"]
    return "\n".join(part["text"] for part in parts if "text" in part and not part.get("thought"))

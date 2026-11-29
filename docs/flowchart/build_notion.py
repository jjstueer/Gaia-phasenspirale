"""Turn content.json into a Notion page (Notion-flavored Markdown with a Mermaid flowchart).

    py docs/flowchart/build_notion.py   ->  docs/flowchart/notion_page.md

Notion renders ```mermaid code blocks as diagrams (switch the block to "Preview" / "Split"
if it shows code). Step explanations become toggles, so the page stays short.
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
C = json.load(open(os.path.join(HERE, "content.json"), encoding="utf-8"))
NODES = {n["id"]: n for n in C["nodes"]}
NUM = {nid: i + 1 for i, nid in enumerate(C["tour"])}
FILL = {"S": ("#eef1f5", "#4a5a6e"), "A": ("#e3f4f1", "#0d7a70"), "W": ("#ecebfd", "#4c47d9"),
        "L": ("#fbefe1", "#a95807"), "H": ("#fbe6ef", "#b5195b")}
TRACK_TITLE = {k: v.get("title", v["name"]) for k, v in C["tracks"].items()}


def mlabel(n):
    t = f'{NUM[n["id"]]} · {n["title"]}'.replace('"', "'")
    return f'"<b>{t}</b><br/>{n["sub"]}"'.replace("[", "(").replace("]", ")")


def mermaid():
    L = ["flowchart TB"]
    for k, (fill, stroke) in FILL.items():
        L.append(f"  classDef {k} fill:{fill},stroke:{stroke},color:#142030,stroke-width:1.5px")
        L.append(f"  classDef {k}next fill:#ffffff,stroke:{stroke},color:#142030,stroke-width:1.5px,stroke-dasharray:5 4")
        L.append(f"  classDef {k}res fill:{fill},stroke:{stroke},color:#142030,stroke-width:3px")
    shared_top = [n for n in C["nodes"] if n["track"] == "S" and n["row"] <= 3]
    for n in shared_top:
        L.append(f'  {n["id"]}[{mlabel(n)}]')
    for k in ["A", "W", "L", "H"]:
        L.append(f'  subgraph T{k}["{TRACK_TITLE[k]}"]')
        L.append("    direction TB")
        for n in C["nodes"]:
            if n["track"] == k:
                L.append(f'    {n["id"]}[{mlabel(n)}]')
        L.append("  end")
    for n in C["nodes"]:
        if n["track"] == "S" and n["row"] > 3:
            L.append(f'  {n["id"]}[{mlabel(n)}]')
    for e in C["edges"]:
        s, t, typ = e[0], e[1], e[2]
        lbl = e[3] if len(e) > 3 else ""
        if typ == "flow":
            L.append(f"  {s} --> {t}")
        else:
            L.append(f'  {s} -.->|"{lbl}"| {t}')
    for n in C["nodes"]:
        suf = {"next": "next", "result": "res"}.get(n["state"], "")
        L.append(f'  class {n["id"]} {n["track"]}{suf}')
    return "\n".join(L)


out = []
out.append(f'<callout icon="🌌" color="blue_bg">\n\t**Die Idee in drei Sätzen**\n'
           + "".join(f"\t{i + 1}. {s}\n" for i, s in enumerate(C["idea"])) + "</callout>")
NOW = C.get("now")
NOWLINE = (f"> **▶ {NOW['label']}** (aktualisiert {NOW['updated']}): {NODES[NOW['node']]['title']} – {NOW['text']}" if NOW else "")
out.append(f"*{C['subtitle']}*")
out.append("## Der Weg von den Daten zu den Ergebnissen")
out.append(" ".join(C["howto"]) + " Die Nummern verweisen auf die Erklärungen weiter unten.")
out.append("```mermaid\n" + mermaid() + "\n```")
if NOW:
    out.append(NOWLINE)
out.append("## Die Schritte im Einzelnen")
cur = None
for nid in C["tour"]:
    n = NODES[nid]
    grp = n["track"]
    if nid in ("chemLH", "nWL"):
        grp = cur
    if grp != cur:
        cur = grp
        out.append(f"### {TRACK_TITLE[grp] if nid != 'dr4' else 'Ausblick'}")
    tag = {"next": " · nächster Schritt", "result": " · Ergebnis"}.get(n["state"], "")
    if NOW and NOW["node"] == nid:
        tag += " · ▶ " + NOW["label"]
    body = (f"\t*{n['sub']}*\n\t**Warum dieser Schritt?** {n['why']}\n\t**Was genau passiert:** {n['how']}\n")
    out.append(f"<details>\n<summary>{NUM[nid]} · {n['title']}{tag}</summary>\n{body}</details>")
out.append("## Offene Fragen")
out.append("Zu diesen Fragen wäre ich für Hinweise, Literatur oder Kritik dankbar – gern direkt als Kommentar auf dieser Seite.")
out.extend(f"{i + 1}. {q}" for i, q in enumerate(C["questions"]))
open(os.path.join(HERE, "notion_page.md"), "w", encoding="utf-8").write("\n\n".join(out) + "\n")
print("wrote notion_page.md,", len("\n\n".join(out)), "chars")

# Plain Markdown for Notion's own "Import → Markdown" (no Notion-only tags).
imp = [f"# {C['title']}", f"*{C['subtitle']}*",
       "> **Die Idee in drei Sätzen**\n>\n" + "\n>\n".join(f"> {i + 1}. {s}" for i, s in enumerate(C["idea"]))]
imp.append("## Der Weg von den Daten zu den Ergebnissen")
imp.append(out[3])
imp.append("```mermaid\n" + mermaid() + "\n```")
if NOW:
    imp.append(NOWLINE)
imp.append("## Die Schritte im Einzelnen")
cur = None
for nid in C["tour"]:
    n = NODES[nid]
    grp = cur if nid in ("chemLH", "nWL") else n["track"]
    if grp != cur:
        cur = grp
        imp.append(f"## {TRACK_TITLE[grp] if nid != 'dr4' else 'Ausblick'}")
    tag = {"next": " · nächster Schritt", "result": " · Ergebnis"}.get(n["state"], "")
    if NOW and NOW["node"] == nid:
        tag += " · ▶ " + NOW["label"]
    imp.append(f"### {NUM[nid]} · {n['title']}{tag}\n*{n['sub']}*\n\n**Warum dieser Schritt?** {n['why']}\n\n"
               f"**Was genau passiert:** {n['how']}")
imp.append("## Offene Fragen")
imp.append("Zu diesen Fragen wäre ich für Hinweise, Literatur oder Kritik dankbar – gern direkt als Kommentar auf dieser Seite.")
imp += [f"{i + 1}. {q}" for i, q in enumerate(C["questions"])]
open(os.path.join(HERE, "Flowchart_fuer_Notion_Import.md"), "w", encoding="utf-8").write("\n\n".join(imp) + "\n")
print("wrote Flowchart_fuer_Notion_Import.md")

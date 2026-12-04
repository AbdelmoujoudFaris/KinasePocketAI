"""Assemble the KinasePocket AI demonstration video.

Pipeline, per scene in demo/jak3/video/narration.json:
  1. edge-tts renders the narration to mp3 and writes word-level VTT timings.
  2. The scene's visual source (card still, figure still, rendered rotation
     frame sequence, or a segment of the live GUI recording) is cut to the
     length of its own narration.
  3. Scenes are concatenated, the narration track is laid under them, and the
     subtitles are burned in.

Nothing here invents imagery: every visual is a file produced earlier by
`render_figures.py`, `cards.py`, `interaction_diagram.py`, or the live browser
recording in `record_gui.py`.
"""

from __future__ import annotations

import argparse
import json
import math
import re
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DEMO = ROOT / "demo" / "jak3"
VIDEO = DEMO / "video"
WORK = VIDEO / "work"
CARDS = VIDEO / "cards"
FRAMES = VIDEO / "frames"
GUI = VIDEO / "gui" / "gui_session.webm"

W, H, FPS = 1920, 1080, 30
FADE = 0.4          # fade in/out at each scene boundary
PAD_TAIL = 0.90     # silence held after each narration line
PAD_HEAD = 0.25     # silence before it


def run(cmd: list[str], **kw) -> subprocess.CompletedProcess:
    proc = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if proc.returncode != 0:
        sys.stderr.write(f"\n$ {' '.join(cmd[:6])} ...\n{proc.stderr[-2500:]}\n")
        raise SystemExit(f"command failed: {cmd[0]}")
    return proc


def probe_duration(path: Path) -> float:
    out = run([
        "ffprobe", "-v", "error", "-show_entries", "format=duration",
        "-of", "default=nw=1:nk=1", str(path),
    ]).stdout.strip()
    return float(out)


# --------------------------------------------------------------------------- #
# narration
# --------------------------------------------------------------------------- #

@dataclass
class Scene:
    id: str
    text: str
    source: dict
    audio: Path
    vtt: Path
    narration_s: float = 0.0
    duration_s: float = 0.0
    start_s: float = 0.0


def synthesise(spec: dict, voice: str, rate: str) -> list[Scene]:
    WORK.mkdir(parents=True, exist_ok=True)
    scenes: list[Scene] = []
    for item in spec["scenes"]:
        audio = WORK / f"{item['id']}.mp3"
        vtt = WORK / f"{item['id']}.vtt"
        if not audio.exists() or not vtt.exists():
            print(f"  tts {item['id']}")
            run([
                sys.executable, "-m", "edge_tts",
                "--voice", voice,
                # `--rate -4%` is parsed as a flag; the = form is required.
                f"--rate={rate}",
                "--text", item["text"],
                "--write-media", str(audio),
                "--write-subtitles", str(vtt),
            ])
        sc = Scene(id=item["id"], text=item["text"], source=item["source"],
                   audio=audio, vtt=vtt)
        sc.narration_s = probe_duration(audio)
        sc.duration_s = PAD_HEAD + sc.narration_s + PAD_TAIL
        scenes.append(sc)
    return scenes


# --------------------------------------------------------------------------- #
# subtitles
# --------------------------------------------------------------------------- #

TS = re.compile(r"(\d+):(\d+):(\d+)[.,](\d+)")


def parse_vtt(path: Path) -> list[tuple[float, float, str]]:
    cues: list[tuple[float, float, str]] = []
    lines = path.read_text(encoding="utf-8").splitlines()
    i = 0
    while i < len(lines):
        if "-->" in lines[i]:
            a, b = lines[i].split("-->")
            ta, tb = TS.search(a), TS.search(b)
            if ta and tb:
                def secs(m: re.Match) -> float:
                    h, mi, s, frac = m.groups()
                    return int(h) * 3600 + int(mi) * 60 + int(s) + float(f"0.{frac}")
                text: list[str] = []
                i += 1
                while i < len(lines) and lines[i].strip():
                    text.append(lines[i].strip())
                    i += 1
                if text:
                    cues.append((secs(ta), secs(tb), " ".join(text)))
                continue
        i += 1
    return cues


def group_cues(cues: list[tuple[float, float, str]], max_chars: int = 62
               ) -> list[tuple[float, float, str]]:
    """edge-tts emits one cue per word; group them into readable lines."""
    out: list[tuple[float, float, str]] = []
    buf: list[str] = []
    start = end = 0.0
    for a, b, word in cues:
        if not buf:
            start = a
        candidate = " ".join(buf + [word])
        if buf and (len(candidate) > max_chars or buf[-1].endswith((".", ":", ";"))):
            out.append((start, end, " ".join(buf)))
            buf, start = [word], a
        else:
            buf.append(word)
        end = b
    if buf:
        out.append((start, end, " ".join(buf)))
    return out


def srt_time(t: float) -> str:
    if t < 0:
        t = 0.0
    h, rem = divmod(t, 3600)
    m, s = divmod(rem, 60)
    ms = int(round((s - int(s)) * 1000))
    if ms == 1000:
        s, ms = int(s) + 1, 0
    return f"{int(h):02d}:{int(m):02d}:{int(s):02d},{ms:03d}"


def wrap_text(text: str, max_chars: int = 108, min_break: int = 42) -> list[str]:
    """Split display text into cues of up to two readable lines.

    Breaking at every sentence end regardless of length produced fragments
    like "JH2:" and "aspartate Asp967." that flash past. A sentence end only
    ends a cue once there is already a cue's worth of text behind it; libass
    wraps the result onto a second line.
    """
    chunks: list[str] = []
    buf: list[str] = []
    for word in text.split():
        candidate = " ".join(buf + [word])
        ends_sentence = bool(buf) and buf[-1].endswith((".", ":", ";", "?", "!"))
        if buf and (len(candidate) > max_chars
                    or (ends_sentence and len(" ".join(buf)) >= min_break)):
            chunks.append(" ".join(buf))
            buf = [word]
        else:
            buf.append(word)
    if buf:
        if chunks and len(" ".join(buf)) < 18:   # don't strand a short tail
            chunks[-1] = chunks[-1] + " " + " ".join(buf)
        else:
            chunks.append(" ".join(buf))
    return chunks


def display_cues(scenes: list[Scene], spec: dict) -> list[tuple[float, float, str]]:
    """Subtitles for the music cut, timed by reading length, not by speech.

    The narration text spells things out so the synthesiser says them properly
    ("P.D.B. three L X K", "leucine nine zero five"). With the voice removed the
    subtitles are the only narration, so they use each scene's `display` text --
    the written form -- and are spread across the scene in proportion to how
    much there is to read.
    """
    by_id = {s["id"]: s for s in spec["scenes"]}
    cues: list[tuple[float, float, str]] = []
    for sc in scenes:
        text = by_id[sc.id].get("display") or sc.text
        chunks = wrap_text(text)
        span = max(sc.duration_s - PAD_HEAD - 0.45, 1.0)
        weights = [max(len(c), 12) for c in chunks]
        total_w = sum(weights)
        t = sc.start_s + PAD_HEAD
        for chunk, w in zip(chunks, weights):
            d = span * w / total_w
            cues.append((t, t + d, chunk))
            t += d
    return cues


def timed_cues(scenes: list[Scene]) -> list[tuple[float, float, str]]:
    cues: list[tuple[float, float, str]] = []
    for sc in scenes:
        off = sc.start_s + PAD_HEAD
        for a, b, text in group_cues(parse_vtt(sc.vtt)):
            cues.append((a + off, b + off, text))
    return cues


def write_srt(cues: list[tuple[float, float, str]], out: Path) -> None:
    blocks = [
        f"{i}\n{srt_time(a)} --> {srt_time(b)}\n{text}\n"
        for i, (a, b, text) in enumerate(cues, start=1)
    ]
    out.write_text("\n".join(blocks), encoding="utf-8")
    print(f"  wrote {out.relative_to(ROOT)} ({len(cues)} cues)")


def ass_time(t: float) -> str:
    t = max(t, 0.0)
    h, rem = divmod(t, 3600)
    m, s = divmod(rem, 60)
    return f"{int(h):d}:{int(m):02d}:{s:05.2f}"


def write_ass(cues: list[tuple[float, float, str]], out: Path) -> None:
    """Write the burn-in subtitles as ASS with an explicit 1920x1080 canvas.

    The `subtitles` filter hands libass a 384x288 script when the SRT carries
    no resolution, so FontSize and the margins are interpreted against that
    canvas: a 38pt font renders at ~140px and 200px side margins exceed the
    canvas width, collapsing the text to one word per line. Declaring
    PlayResX/PlayResY here makes every unit mean a real 1080p pixel.
    """
    head = (
        "[Script Info]\n"
        "ScriptType: v4.00+\n"
        "PlayResX: 1920\n"
        "PlayResY: 1080\n"
        "WrapStyle: 0\n"
        "ScaledBorderAndShadow: yes\n"
        "YCbCr Matrix: TV.709\n\n"
        "[V4+ Styles]\n"
        "Format: Name, Fontname, Fontsize, PrimaryColour, SecondaryColour, "
        "OutlineColour, BackColour, Bold, Italic, Underline, StrikeOut, "
        "ScaleX, ScaleY, Spacing, Angle, BorderStyle, Outline, Shadow, "
        "Alignment, MarginL, MarginR, MarginV, Encoding\n"
        # BorderStyle 3 draws a plate in BackColour behind the line (Outline is
        # its padding), so the text stays readable over the dense GUI frames
        # as well as over the plain cards.
        "Style: Main,Segoe UI,42,&H00F3EDE6,&H00F3EDE6,&H00101418,&H5A0C1014,"
        "0,0,0,0,100,100,0,0,3,10,0,2,240,240,58,1\n\n"
        "[Events]\n"
        "Format: Layer, Start, End, Style, Name, MarginL, MarginR, MarginV, "
        "Effect, Text\n"
    )
    lines = [
        f"Dialogue: 0,{ass_time(a)},{ass_time(b)},Main,,0,0,0,,"
        f"{text.replace(chr(10), ' ')}"
        for a, b, text in cues
    ]
    out.write_text(head + "\n".join(lines) + "\n", encoding="utf-8")


# --------------------------------------------------------------------------- #
# visuals
# --------------------------------------------------------------------------- #

def still_clip(image: Path, dur: float, out: Path, zoom: float = 1.08) -> None:
    """A still with a slow push-in, so the frame is never completely static."""
    d = max(int(dur * FPS), 2)
    run([
        "ffmpeg", "-y", "-loop", "1", "-framerate", str(FPS), "-i", str(image),
        "-t", f"{dur:.3f}",
        "-vf",
        f"scale={W*2}:{H*2}:flags=lanczos,"
        f"zoompan=z='min(1+(on/{d})*{zoom - 1:.5f},{zoom})'"
        f":x='iw/2-(iw/zoom/2)':y='ih/2-(ih/zoom/2)':d=1:s={W}x{H}:fps={FPS},"
        f"fade=t=in:st=0:d={FADE},fade=t=out:st={max(dur - FADE, 0):.3f}:d={FADE},"
        f"format=yuv420p",
        "-an", "-c:v", "libx264", "-preset", "medium", "-crf", "18",
        "-pix_fmt", "yuv420p", "-r", str(FPS), str(out),
    ])


def frames_clip(prefix: str, dur: float, out: Path) -> None:
    """Rendered 3Dmol rotation frames, played at full frame rate and looped.

    Every sequence is exactly one 360 degree revolution, so looping it is
    seamless. Stretching one revolution across the whole scene instead would
    drop the playback rate to ~6 fps and make the rotation judder.
    """
    files = sorted(FRAMES.glob(f"{prefix}_*.png"))
    if not files:
        raise SystemExit(f"no frames for {prefix}")
    loops = max(math.ceil(dur * FPS / len(files)), 1)
    run([
        "ffmpeg", "-y",
        "-stream_loop", str(loops), "-framerate", str(FPS),
        "-i", str(FRAMES / f"{prefix}_%04d.png"),
        "-t", f"{dur:.3f}",
        "-vf",
        f"scale={W}:{H}:flags=lanczos,fps={FPS},"
        f"fade=t=in:st=0:d={FADE},fade=t=out:st={max(dur - FADE, 0):.3f}:d={FADE},"
        f"format=yuv420p",
        "-an", "-c:v", "libx264", "-preset", "medium", "-crf", "18",
        "-pix_fmt", "yuv420p", "-r", str(FPS), str(out),
    ])


def gui_clip(start: float, want: float, dur: float, out: Path) -> None:
    """A segment of the live browser recording, fitted to the narration.

    The segment is `want` seconds of real footage; if the narration is longer,
    the footage is slowed slightly rather than cut short or looped, so what is
    shown remains the recording that actually happened.
    """
    if not GUI.exists():
        raise SystemExit(f"GUI recording missing: {GUI}")
    factor = want / dur if dur > 0 else 1.0
    run([
        "ffmpeg", "-y", "-ss", f"{start:.3f}", "-t", f"{want:.3f}", "-i", str(GUI),
        "-vf",
        f"setpts=PTS/{factor:.6f},scale={W}:{H}:flags=lanczos,fps={FPS},"
        f"fade=t=in:st=0:d={FADE},fade=t=out:st={max(dur - FADE, 0):.3f}:d={FADE},"
        f"format=yuv420p",
        "-t", f"{dur:.3f}",
        "-an", "-c:v", "libx264", "-preset", "medium", "-crf", "19",
        "-pix_fmt", "yuv420p", "-r", str(FPS), str(out),
    ])


def music_bed(source: Path, total: float, out: Path) -> None:
    """Loop the supplied track to cover the film, crossfading each repeat.

    A hard loop of a 54 s track would click audibly five times. Each repetition
    is crossfaded into the next instead, then the whole bed is levelled and
    faded at both ends.
    """
    src_len = probe_duration(source)
    xf = 2.0
    period = max(src_len - xf, 1.0)
    copies = max(math.ceil((total - src_len) / period) + 1, 1)

    cmd = ["ffmpeg", "-y"]
    for _ in range(copies):
        cmd += ["-i", str(source)]
    if copies == 1:
        chain = f"[0:a]atrim=0:{total:.3f}[mix];"
    else:
        parts = []
        prev = "0:a"
        for i in range(1, copies):
            label = f"x{i}"
            parts.append(f"[{prev}][{i}:a]acrossfade=d={xf}:c1=tri:c2=tri[{label}]")
            prev = label
        chain = ";".join(parts) + f";[{prev}]atrim=0:{total:.3f}[mix];"
    fade_out = max(total - 4.0, 0.0)
    cmd += [
        "-filter_complex",
        chain +
        f"[mix]aresample=48000,aformat=channel_layouts=stereo,"
        f"afade=t=in:st=0:d=1.6,afade=t=out:st={fade_out:.3f}:d=4,"
        # No speech to sit under, so this is the only audio: levelled to sit
        # present but clearly in the background.
        f"loudnorm=I=-18:TP=-1.5:LRA=11[out]",
        "-map", "[out]", "-t", f"{total:.3f}",
        "-c:a", "aac", "-b:a", "192k", "-ar", "48000", "-ac", "2", str(out),
    ]
    run(cmd)


def build_visual(sc: Scene, out: Path) -> None:
    kind = sc.source["kind"]
    if kind == "card":
        still_clip(CARDS / f"{sc.source['name']}.png", sc.duration_s, out)
    elif kind == "still":
        still_clip(DEMO / sc.source["path"], sc.duration_s, out, zoom=1.10)
    elif kind == "frames":
        frames_clip(sc.source["prefix"], sc.duration_s, out)
    elif kind == "gui":
        gui_clip(float(sc.source["start"]), float(sc.source["duration"]),
                 sc.duration_s, out)
    else:
        raise SystemExit(f"unknown source kind: {kind}")


# --------------------------------------------------------------------------- #
# assembly
# --------------------------------------------------------------------------- #

def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(DEMO / "KinasePocketAI_JAK3_demonstration.mp4"))
    ap.add_argument("--keep-work", action="store_true")
    ap.add_argument(
        "--music",
        help="path to a music track; builds the speechless cut, with the track "
             "looped under the picture and the subtitles written out in full "
             "rather than spelled for the synthesiser",
    )
    args = ap.parse_args()
    music_cut = bool(args.music)

    for tool in ("ffmpeg", "ffprobe"):
        if not shutil.which(tool):
            raise SystemExit(f"{tool} not on PATH")

    spec = json.loads((VIDEO / "narration.json").read_text(encoding="utf-8"))
    WORK.mkdir(parents=True, exist_ok=True)

    print("1. narration")
    scenes = synthesise(spec, spec["voice"], spec["rate"])
    t = 0.0
    for sc in scenes:
        sc.start_s = t
        t += sc.duration_s
    total = t
    print(f"   {len(scenes)} scenes, {total:.1f} s ({total/60:.2f} min)")
    for sc in scenes:
        print(f"   {sc.start_s:7.2f}  {sc.duration_s:6.2f}  {sc.id}")

    silent = WORK / "video_track.mp4"
    if silent.exists():
        # The picture carries no subtitles and no audio, so a second cut only
        # needs a new mux. Delete video_track.mp4 to force a re-render.
        print("2-3. video track already built, reusing it")
    else:
        print("2. visuals")
        clips: list[Path] = []
        for sc in scenes:
            clip = WORK / f"v_{sc.id}.mp4"
            if not clip.exists():
                print(f"  {sc.id} <- {sc.source['kind']}")
                build_visual(sc, clip)
            clips.append(clip)

        print("3. video track")
        concat_list = WORK / "concat.txt"
        concat_list.write_text(
            "".join(f"file '{c.as_posix()}'\n" for c in clips), encoding="utf-8")
        run(["ffmpeg", "-y", "-f", "concat", "-safe", "0", "-i", str(concat_list),
             "-c", "copy", str(silent)])

    if music_cut:
        print("4. music bed")
        track = WORK / "music_bed.m4a"
        music_bed(Path(args.music), total, track)
    else:
        print("4. narration track")
        # Each line is padded to its scene's length, then the lines are joined,
        # so the audio stays locked to the visual it describes.
        parts = []
        for sc in scenes:
            padded = WORK / f"a_{sc.id}.wav"
            run(["ffmpeg", "-y", "-i", str(sc.audio),
                 "-af", f"adelay={int(PAD_HEAD*1000)}|{int(PAD_HEAD*1000)},"
                        f"apad,aresample=48000",
                 "-t", f"{sc.duration_s:.3f}", "-ac", "2", "-ar", "48000",
                 str(padded)])
            parts.append(padded)
        a_list = WORK / "audio_concat.txt"
        a_list.write_text("".join(f"file '{p.as_posix()}'\n" for p in parts),
                          encoding="utf-8")
        track = WORK / "narration.m4a"
        run(["ffmpeg", "-y", "-f", "concat", "-safe", "0", "-i", str(a_list),
             "-af", "loudnorm=I=-16:TP=-1.5:LRA=11",
             "-c:a", "aac", "-b:a", "192k", str(track)])

    print("5. subtitles")
    cues = display_cues(scenes, spec) if music_cut else timed_cues(scenes)
    srt = Path(args.out).with_suffix(".srt")
    write_srt(cues, srt)
    ass = WORK / ("subtitles_music.ass" if music_cut else "subtitles.ass")
    write_ass(cues, ass)

    print("6. mux")
    out = Path(args.out)
    ass_arg = ass.as_posix().replace(":", "\\:")
    run([
        "ffmpeg", "-y", "-i", str(silent), "-i", str(track),
        "-vf", f"ass='{ass_arg}'",
        "-c:v", "libx264", "-preset", "slow", "-crf", "19",
        "-pix_fmt", "yuv420p", "-movflags", "+faststart",
        # 48 kHz: the sample rate every delivery platform accepts. Without an
        # explicit -ar, ffmpeg carried the concat filter's rate through to the
        # AAC stream and produced a 96 kHz file.
        "-c:a", "aac", "-b:a", "192k", "-ar", "48000", "-ac", "2",
        "-shortest", str(out),
    ])

    if not args.keep_work:
        # Keep the narration audio, its word timings and the subtitle file:
        # those are the provenance of what is said and when. Drop the encoded
        # intermediates, which are ~140 MB and are regenerated by re-running
        # this script.
        # video_track.mp4 is kept: it is the subtitle-free picture, so another
        # audio cut can be muxed without re-encoding every scene.
        for pattern in ("v_*.mp4", "a_*.wav", "narration.m4a",
                        "music_bed.m4a", "*.txt"):
            for stale in WORK.glob(pattern):
                stale.unlink()

    print(f"\nwrote {out.relative_to(ROOT)}  "
          f"{out.stat().st_size/1_048_576:.1f} MiB  {probe_duration(out):.1f} s")
    print(f"wrote {srt.relative_to(ROOT)}")


if __name__ == "__main__":
    main()

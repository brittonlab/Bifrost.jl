# How render.sh, journal-compare.sh and docs/publish.sh say what they are doing, in the
# manner of pacman: a line `:: Phase...` for each phase, then a line `(i/N) step` for each
# of its N steps. render-steps.sh and docs/publish.sh source this file.
#
# On a terminal, a phase line is bold unless NO_COLOR is set; a long step's line shows
# its elapsed time, rewritten in place about once a second; and a finished step's line
# ends, right-aligned, in a bar of the phase's steps done out of N. Elsewhere, in a pipe
# or a log, every line is written once, with no carriage return or escape code, and a
# long step writes one line as it starts and one as it ends.
#
# `progress_prefixes` holds the path prefixes left out of what a step says, so that a
# line names a file from the folder the reader is in. `progress_subject`, when set, names
# what each phase is of, such as the paper when a publish renders several.

progress_tty=false
[[ -t 1 ]] && progress_tty=true
progress_bold=
progress_plain=
if [[ $progress_tty == true && -z ${NO_COLOR:-} ]]; then
  progress_bold=$'\e[1m'
  progress_plain=$'\e[0m'
fi
progress_total=0
progress_done=0
progress_prefixes=()
progress_subject=

# phase TEXT N: start a phase of N steps.
phase() {
  printf '%s:: %s%s...%s\n' "$progress_bold" "${progress_subject:+$progress_subject: }" \
    "$1" "$progress_plain"
  progress_total=$2
  progress_done=0
}

# _progress_time SECONDS: the time as m:ss.
_progress_time() {
  printf '%d:%02d' $(($1 / 60)) $(($1 % 60))
}

# _progress_bar: the phase's steps done, as pacman draws them: [####----] 100%.
_progress_bar() {
  local width=20 filled bar
  filled=$((progress_done * width / progress_total))
  bar=$(printf '%*s' "$filled" '' | tr ' ' '#')$(printf '%*s' $((width - filled)) '' |
                                                   tr ' ' '-')
  printf '[%s] %3d%%' "$bar" $((progress_done * 100 / progress_total))
}

# _progress_show TEXT RIGHT END: on a terminal, TEXT with RIGHT at the right edge, then
# END, a newline or a carriage return. A line rewritten in place is cut to the width, so
# that it does not wrap; a final line too long for RIGHT is written without it. The last
# column of the terminal stays empty, so that a full line ends short of a wrap.
_progress_show() {
  local text=$1 right=$2 end=$3 columns
  columns=$(($(tput cols 2> /dev/null || echo 80) - 1))
  if [[ $end == $'\r' ]] && ((${#text} + ${#right} + 1 > columns)); then
    text=${text:0:$((columns - ${#right} - 2))}
  fi
  if ((${#text} + ${#right} + 1 > columns)); then
    printf '%s\e[K%s' "$text" "$end"
  else
    printf '%s%*s\e[K%s' "$text" $((columns - ${#text})) "$right" "$end"
  fi
}

# step TEXT: a step done at once.
step() {
  progress_done=$((progress_done + 1))
  local line="($progress_done/$progress_total) $1"
  if [[ $progress_tty == true ]]; then
    _progress_show "$line" "$(_progress_bar)" $'\n'
  else
    printf '%s\n' "$line"
  fi
}

# step_run TEXT LOG COMMAND...: a long step. COMMAND's output is appended to LOG. On
# failure, the last 40 lines of LOG go to stderr, or all of it with progress_log=all, and
# the step's status is returned.
step_run() {
  local text=$1 log=$2 start=$SECONDS status=0 pid line
  shift 2
  line="($((progress_done + 1))/$progress_total) $text"
  if [[ $progress_tty == true ]]; then
    "$@" >> "$log" 2>&1 &
    pid=$!
    while kill -0 "$pid" 2> /dev/null; do
      _progress_show "$line" "$(_progress_time $((SECONDS - start)))" $'\r'
      sleep 0.2  # so that a short step ends promptly
    done
    wait "$pid" || status=$?
  else
    printf '%s...\n' "$line"
    "$@" >> "$log" 2>&1 || status=$?
  fi
  progress_done=$((progress_done + 1))
  local took
  took=$(_progress_time $((SECONDS - start)))
  if [[ $status -ne 0 ]]; then
    if [[ $progress_tty == true ]]; then
      _progress_show "$line: failed after $took" "" $'\n'
    else
      printf '%s: failed after %s\n' "$line" "$took"
    fi
    if [[ ${progress_log:-} == all ]]; then
      cat "$log" >&2
    else
      tail -n 40 "$log" >&2
    fi
    echo "render: $text failed; the full log is $log" >&2
    return "$status"
  fi
  if [[ $progress_tty == true ]]; then
    _progress_show "$line: done in $took" "$(_progress_bar)" $'\n'
  else
    printf '%s: done in %s\n' "$line" "$took"
  fi
}

# _progress_short TEXT: TEXT without the prefixes of progress_prefixes.
_progress_short() {
  local text=$1 prefix
  for prefix in "${progress_prefixes[@]}"; do
    text=${text//"$prefix"/}
  done
  printf '%s' "$text"
}

# step_say TEXT COMMAND...: a short step that reports what COMMAND printed last, without
# the prefixes of progress_prefixes. On failure, COMMAND's output goes to stderr as it is,
# and its status is returned.
step_say() {
  local text=$1 output status=0
  shift
  output=$("$@" 2>&1) || status=$?
  if [[ $status -ne 0 ]]; then
    step "$text: failed"
    printf '%s\n' "$output" >&2
    return "$status"
  fi
  output=$(_progress_short "${output##*$'\n'}")
  step "$text${output:+: $output}"
}

# The manual reports its own steps. Forward those lines while keeping the whole log.
step_build() {
  local text=$1 log=$2 start=$SECONDS status=0
  shift 2
  printf '(%d/%d) %s...\n' "$((progress_done + 1))" "$progress_total" "$text"
  "$@" 2>&1 | tee -a "$log" |
    awk '/^:: |^\[ Info: [A-Z][a-zA-Z]+:/ {print; fflush()}' || status=$?
  if [[ $status -ne 0 ]]; then
    tail -n 40 "$log" >&2
    echo "render: $text failed; the full log is $log" >&2
    return "$status"
  fi
  step "$text done in $(_progress_time $((SECONDS - start)))"
}

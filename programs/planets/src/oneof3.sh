#!/bin/bash
# run a command while one worker of my own running search is paused (process limit 3)
W=$(pgrep -f 'src/(halosearch2|haloinj3).py' | tail -1); [ -n "$W" ] && kill -STOP $W; "$@"; [ -n "$W" ] && kill -CONT $W

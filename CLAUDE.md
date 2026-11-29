# CLAUDE.md

## Claude Hub tracking

Barik tracks his tasks in the Google Sheet **Claude Hub** (spreadsheet ID `1VGFa_r5Gu4AACaI4LA5t74qtVWpOv7eGDeT96fQpY9A`), tab **Projects**. This repo's rows are the ones where `Project or goal` is **"Pele nuclear project"**. Use the Google Sheets connector.

- **At the start of a session,** read this project's rows so you know what's open.
- **When your work finishes a task,** update its row before you end your turn:
  - `Done` → TRUE
  - `Done on` → today's date, `YYYY-MM-DD` (America/Denver)
  - `Details` → a short note on what was done (add the PR link if there is one)
- **Partial progress:** add a note to `Details`, but leave `Done` unchecked.
- **A follow-up Barik has to do himself** (run something on his desktop, review a branch, a step only he can do): add a new row with the same `#`, `Project or goal` and `Type`, `Done` FALSE, the right `Device` (blank = phone, `Computer`, or `Desktop` for SolidWorks/NX/ParaView/Cubit/MOOSE), and a new unique `ID` (`P-` plus 6 lowercase letters/digits).
- Find columns by header name and rows by `ID`, never by position. Re-read the sheet right before writing, because Barik and other agents edit it too.
- Don't delete, reorder or rename rows. Don't touch other projects' rows, other tabs, or the archive tabs.
- If the Sheets connector isn't available, say so at the end of your reply and list which row IDs should be updated and how.

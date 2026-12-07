FROM python:3.11-slim

WORKDIR /app

COPY pyproject.toml LICENSE README.md blindspot_explorer.html ./
COPY src ./src

RUN pip install --no-cache-dir .

ENV BLINDSPOT_HOST=0.0.0.0
ENV PORT=7860
ENV PYTHONUNBUFFERED=1

EXPOSE 7860

CMD ["blindspot-web"]
